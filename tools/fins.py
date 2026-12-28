# /// script
# dependencies = ["trimesh", "numpy", "scipy", "networkx", "shapely", "embreex", "rtree"]
# ///
"""Generate break-away support boxes for a part standing in print orientation.

Reads an oriented mesh (z = 0 is the build plate) and writes a JSON description of
the support walls, their contact tines and their flared feet, which
src/supported.py turns into solids next to the part.

Concept:
  * under each overhang that needs support, a box of single-line vertical walls
    (FIN_T, one extrusion): a wall along the outline of the area, except where the
    part's own wall stands beside it and holds that edge of the ceiling, a few inner
    walls only where the ceiling would otherwise bridge more than WALL_PITCH, and,
    under tall boxes, a cross wall every STATION to brace them,
  * the walls stop two layers (VGAP) below the part and CLEARANCE beside it;
    narrow contact tines bridge that gap so only they touch,
  * walls that end beside a part wall are tied to it by tines: TINES_NEAR_BASE
    close together near the base, then one every UPPER_TINE_EVERY layers,
  * walls have rounded top corners,
  * walls that start on the build plate stand on a wide elliptical foot, BASE_T
    thick; walls standing on the part get no foot, only tines underneath,
  * horizontal holes up to HOLE_OK across print unsupported; larger ones up to
    HOLE_MAX get one thin wall along their axis, with the same tines,
  * threaded holes (--threads THREADS.json) get no support,
  * with --key-slots, the supports in round openings through the rear wall (the
    part's -Y face) get a key plate at the opening's mouth: a wall KEY_T thick
    across the opening with a vertical slot in its outer face, for a flat
    screwdriver to twist the support loose.

usage: uv run tools/fins.py ORIENTED.stl OUT.json [--threads THREADS.json] [--key-slots]
"""
import json
import math
import sys
import time

import numpy as np
import trimesh
from scipy.spatial import cKDTree
from shapely import affinity, contains_xy
from shapely.geometry import LineString, MultiPoint, Point, Polygon, box
from shapely.ops import nearest_points, unary_union

# ---- spec -----------------------------------------------------------------------
LAYER = 0.16            # layer height the tines are sized for
FIRST_LAYER = 0.2       # first layer height (the slicers' default with 0.16 layers)
CLEARANCE = 0.3         # support-to-part gap, sideways (0.2 stuck to ABS-GF walls)
VGAP = 2 * LAYER        # support-to-part gap above and below: two layers
TINE_H = LAYER          # wall tine height: one layer
TINE_W = 0.4            # tine width (spec: 0.4-0.8; the smallest, they grip ABS-GF hard)
TINES_NEAR_BASE = 3     # wall tines in the wall's lowest part
BASE_TINE_EVERY = 3     # ... one every 3 layers there
UPPER_TINE_EVERY = 62   # above that, one wall tine every 62 layers (about 1 cm)
BASE_T = FIRST_LAYER + 2 * LAYER   # flared foot: three layers
# ---- choices the spec leaves open -----------------------------------------------
FIN_T = 0.45            # wall: one line of a 0.4 mm nozzle
HOLE_FIN_T = 0.45       # wall inside a hole: one line
WALL_PITCH = 10.0       # walls of a box at most this far apart (the ceiling bridges)
SHELL_MIN_W = 3.0       # narrower areas get one wall down the middle
STATION = 25.0          # cross walls under tall boxes at most this far apart
STATION_MIN_H = 15.0    # ... under boxes taller than this
CONTACT_W = 0.45        # top and bottom tines at most this wide across a thick wall
KEY_T = 2.7             # key plate thickness
KEY_SLOT_W = 1.2        # its screwdriver slot: width
KEY_SLOT_D = 1.5        # ... and depth into the plate's outer face
REAR_WALL_Y = -59.5     # openings whose supports lie in front of this get key plates
POST_W = 2.4            # post width, along the wall
TOP_BAND = 1.5          # solid band under the ceiling, above the branches
BRANCH_D = 12.0         # branches start at most this far below the ceiling; lower, only posts
ARCH_MIN_FIN = 4.0      # walls shorter than this do not branch
TOP_TINE_PITCH = 10.0   # contact tines along the wall's top (and bottom): about one a cm
ADJ_PROBE = 0.5         # an outline wall with the part's wall this far past its gap is dropped
TOP_ROUND = 1.0         # radius of the rounded top corners
BASE_FLARE = 1.5        # foot reaches this far past the wall's plate contact
BASE_W = 2.8            # foot width across the wall
OVERHANG_DEG = 45.0     # faces flatter than this from horizontal need support
CANTILEVER = 1.0        # a ledge this wide prints unsupported
BRIDGE_MAX = 5.0        # a ceiling held on both sides bridges this far (needs no support)
MIN_FIN_H = 0.6         # shorter walls than this are not made
MAX_TINE_GAP = 0.8      # tines longer than this are not made
HOLE_OK = 7.0           # a horizontal round hole this wide prints unsupported
HOLE_MAX = 10.0         # ... up to this, a hole gets one thin wall; above, a shell
OUTLINE_TOL = 0.06      # wall outlines are simplified this far, toward the inside
STEP = 0.25             # sampling step along a wall
DEBUG_BRANCH = False   # log the tree step (tools debugging)
RES = 0.25              # raster step of the bridging test
ZS = CLEARANCE / VGAP   # z stretch that makes the sideways and vertical gaps read alike


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def on_grid(z):
    """the first layer boundary at or above z."""
    if z <= FIRST_LAYER:
        return FIRST_LAYER if z > 1e-6 else 0.0
    return FIRST_LAYER + math.ceil((z - FIRST_LAYER) / LAYER - 1e-6) * LAYER


class Part:
    def __init__(self, path):
        m = trimesh.load(path)
        m.merge_vertices(digits_vertex=4)
        self.m = m
        self.ray = trimesh.ray.ray_pyembree.RayMeshIntersector(m)
        self.top = m.bounds[1, 2] + 5
        self.pq = trimesh.proximity.ProximityQuery(m)
        # clearance is measured with z stretched by ZS, so a gap of VGAP above or
        # below and CLEARANCE beside both read as CLEARANCE
        ms = m.copy()
        ms.vertices[:, 2] *= ZS
        self.ms = ms
        self.pqs = trimesh.proximity.ProximityQuery(ms)
        # dense surface samples: points farther than NEAR from all of them are
        # surely more than CLEARANCE from the part, and skip the exact query
        n = int(min(3e6, ms.area / 0.25 ** 2))
        samp, _ = trimesh.sample.sample_surface_even(ms, n)
        self.kd = cKDTree(np.vstack([samp, ms.vertices]))
        self.near = 0.6

    def clearance(self, pts):
        """stretched distance from points to the part, negative inside it (exact
        near the part; a lower bound of at least NEAR - 0.35 elsewhere)."""
        pts = np.asarray(pts, float).reshape(-1, 3).copy()
        pts[:, 2] *= ZS
        dk, _ = self.kd.query(pts, distance_upper_bound=self.near)
        out = np.full(len(pts), self.near)
        close = np.nonzero(np.isfinite(dk))[0]
        for i in range(0, len(close), 5000):
            idx = close[i:i + 5000]
            out[idx] = -self.pqs.signed_distance(pts[idx])
        return out

    # all crossings of vertical rays through xy, sorted by z
    def columns(self, xy):
        xy = np.asarray(xy, float).reshape(-1, 2)
        o = np.column_stack([xy, np.full(len(xy), -1.0)])
        d = np.tile([0, 0, 1.0], (len(xy), 1))
        loc, ir, it = self.ray.intersects_location(o, d, multiple_hits=True)
        out = [[] for _ in range(len(xy))]
        for p, r, t in zip(loc, ir, it):
            out[r].append((p[2], t))
        cols = []
        for hits in out:
            hits.sort()
            # drop doubled hits on a shared edge
            ded = []
            for z, t in hits:
                if ded and abs(z - ded[-1][0]) < 1e-5:
                    continue
                ded.append((z, t))
            cols.append(ded)
        return cols

    def horizontal(self, origins, dirs):
        """distance to the first hit of horizontal rays (inf for none)."""
        o = np.asarray(origins, float).reshape(-1, 3)
        d = np.asarray(dirs, float).reshape(-1, 3)
        loc, ir, _ = self.ray.intersects_location(o, d, multiple_hits=False)
        dist = np.full(len(o), np.inf)
        for p, r in zip(loc, ir):
            dist[r] = min(dist[r], np.linalg.norm(p - o[r]))
        return dist

    def section(self, z):
        s = self.m.section(plane_origin=[0, 0, z], plane_normal=[0, 0, 1])
        if s is None:
            return Polygon()
        p2, _ = s.to_planar(to_2D=np.eye(4))
        return unary_union(list(p2.polygons_full)).buffer(0)


def free_interval(col, z):
    """(bottom, top) of the air around height z in a column; None if z is in solid
    or the column cannot be read (odd crossings)."""
    zs = [h[0] for h in col]
    if len(zs) % 2:
        return None
    below = 0.0
    for i in range(0, len(zs), 2):
        a, b = zs[i], zs[i + 1]
        if z < a:
            return (below, a)
        if z <= b:
            return None
        below = b
    return (below, math.inf)


def one_sided(pts, tol, below):
    """drop vertices of a polyline (x increasing) while the result stays on one
    side of it (below or above) and within tol of it."""
    pts = np.asarray(pts, float)
    keep = [0]

    def rec(i, j):
        if j <= i + 1:
            return
        x0, z0 = pts[i]
        x1, z1 = pts[j]
        xs = pts[i + 1:j, 0]
        zl = z0 + (z1 - z0) * (xs - x0) / max(x1 - x0, 1e-12)
        dz = pts[i + 1:j, 1] - zl              # > 0: the vertex lies above the chord
        bad = (dz < -1e-9) if below else (dz > 1e-9)
        far = np.abs(dz) > tol
        worst = bad | far
        if worst.any():
            k = i + 1 + int(np.argmax(np.where(worst, np.abs(dz) + 1, 0)))
            rec(i, k)
            keep.append(k)
            rec(k, j)

    rec(0, len(pts) - 1)
    keep.append(len(pts) - 1)
    return pts[sorted(set(keep))]


# ---- which overhangs need support -------------------------------------------------
def overhang_regions(P):
    m = P.m
    n = m.face_normals
    c = m.triangles_center
    ov = (-n[:, 2] > math.sin(math.radians(OVERHANG_DEG)) + 1e-4) & (c[:, 2] > 0.3)
    idx = np.nonzero(ov)[0]
    adj = m.face_adjacency
    keep = ov[adj[:, 0]] & ov[adj[:, 1]]
    groups = trimesh.graph.connected_components(adj[keep], nodes=idx, min_len=1)
    regions = []
    for g in groups:
        g = np.asarray(g)
        if m.area_faces[g].sum() < 0.5:
            continue
        polys = [Polygon(t[:, :2]) for t in m.triangles[g]]
        fp = unary_union([p.buffer(0.005) for p in polys if p.area > 1e-10]).buffer(-0.005)
        if fp.is_empty or fp.area < 0.5:
            continue
        regions.append(dict(faces=set(g.tolist()), fp=fp,
                            flat=float((-n[g, 2] > 0.999).mean()),
                            zmin=float(m.triangles[g][:, :, 2].min()),
                            zmax=float(m.triangles[g][:, :, 2].max())))
    return regions


def region_hit(col, faces):
    """lowest crossing in the column that lies on the region, with its index."""
    for i, (z, t) in enumerate(col):
        if t in faces and i % 2 == 0:   # entering solid from below
            return i, z
    return None, None


def needs_support(P, R):
    """the part of a region's footprint that is neither a short ledge nor a bridge."""
    fp = R["fp"]
    faces = R["faces"]
    # points along the footprint's edge, with the side the edge faces
    pts, outs = [], []
    for ring in [g.exterior for g in getattr(fp, "geoms", [fp])] + \
                [i for g in getattr(fp, "geoms", [fp]) for i in g.interiors]:
        L = ring.length
        k = max(4, int(L / 0.4))
        for j in range(k):
            a = ring.interpolate(j * L / k)
            b = ring.interpolate((j + 0.5) * L / k)
            t = np.array([b.x - a.x, b.y - a.y])
            if np.linalg.norm(t) < 1e-9:
                continue
            t /= np.linalg.norm(t)
            nrm = np.array([t[1], -t[0]])
            p = np.array([a.x, a.y])
            if not fp.buffer(1e-3).contains(Point(*(p - 0.1 * nrm))):
                nrm = -nrm
            pts.append(p)
            outs.append(nrm)
    if not pts:
        return Polygon()
    pts = np.array(pts)
    outs = np.array(outs)
    # local height of the region at each edge point
    inner = P.columns(pts - 0.15 * outs)
    zr = []
    for col in inner:
        _, z = region_hit(col, faces)
        zr.append(z if z is not None else R["zmin"])
    zr = np.array(zr)
    # an edge is held if solid part lies just past it, just below the overhang
    q = pts + 0.4 * outs
    qc = P.columns(q)
    held = np.array([free_interval(col, z - 0.4) is None and len(col) % 2 == 0
                     for col, z in zip(qc, zr)])
    S = pts[held]
    # raster of the footprint
    x0, y0, x1, y1 = fp.bounds
    xs = np.arange(x0 + RES / 2, x1, RES)
    ys = np.arange(y0 + RES / 2, y1, RES)
    X, Y = np.meshgrid(xs, ys)
    M = contains_xy(fp, X, Y)
    if not M.any():
        return Polygon()
    if len(S) == 0:
        need = M
    else:
        tree = cKDTree(S)
        dist, _ = tree.query(np.column_stack([X.ravel(), Y.ravel()]))
        dist = dist.reshape(X.shape)
        cant = dist <= CANTILEVER
        heldpx = dist <= 0.5   # raster cells at a held edge
        bridged = np.zeros_like(M)
        K = int(BRIDGE_MAX / RES)
        for ang in np.arange(0, 180, 22.5):
            dx, dy = math.cos(math.radians(ang)), math.sin(math.radians(ang))
            ends = []
            for sgn in (1, -1):
                last_ok = np.zeros_like(M)      # end cell is held
                length = np.full(M.shape, np.inf)
                alive = M.copy()
                for k in range(1, K + 1):
                    ix = np.rint((X + sgn * k * RES * dx - x0) / RES - 0.5).astype(int)
                    iy = np.rint((Y + sgn * k * RES * dy - y0) / RES - 0.5).astype(int)
                    inside = (ix >= 0) & (iy >= 0) & (ix < M.shape[1]) & (iy < M.shape[0])
                    nxt = np.zeros_like(M)
                    nxt[inside] = M[iy[inside], ix[inside]]
                    stop = alive & ~nxt
                    # the cell before leaving
                    px = np.rint((X + sgn * (k - 1) * RES * dx - x0) / RES - 0.5).astype(int)
                    py = np.rint((Y + sgn * (k - 1) * RES * dy - y0) / RES - 0.5).astype(int)
                    px = np.clip(px, 0, M.shape[1] - 1)
                    py = np.clip(py, 0, M.shape[0] - 1)
                    last_ok[stop] = heldpx[py[stop], px[stop]]
                    length[stop] = k * RES
                    alive &= nxt
                ends.append((last_ok, length))
            (ha, la), (hb, lb) = ends
            bridged |= ha & hb & (la + lb <= BRIDGE_MAX)
        need = M & ~cant & ~bridged
    if need.sum() * RES * RES < 1.0:
        return Polygon()
    cells = MultiPoint(np.column_stack([X[need], Y[need]])).buffer(RES * 0.75, 4)
    return cells.buffer(1.0).intersection(fp).buffer(0)


# ---- walls ------------------------------------------------------------------------
class FinMaker:
    def __init__(self, P):
        self.P = P
        self.fins = []
        self.boxes = []
        self.bases = []
        self.pending = []
        self.t = FIN_T
        self.slot_at = None

    def probes(self, p, u, v, along):
        """points around a wall slab at p: centre, then its sides and ends, CLEARANCE out."""
        w = self.t / 2 + CLEARANCE
        out = [p]
        for a in along:
            for b in (-w, 0.0, w):
                if a == 0 and b == 0:
                    continue
                out.append(p + a * u + b * v)
        return out

    def slab(self, cols, faces):
        """(bottom, top, on_bed, ceiling, floor) of a slab from its probe columns."""
        i, zt = region_hit(cols[0], faces)
        if i is None:
            return None
        fi = free_interval(cols[0], zt - 1e-4)
        if fi is None:
            return None
        zb, _ = fi
        zm = 0.5 * (zb + zt)
        top, bot = zt, zb
        for col in cols[1:]:
            f = free_interval(col, zm)
            if f is None:
                return None
            bot = max(bot, f[0])
            top = min(top, f[1])
        on_bed = bot < 1e-3
        # a wall that rests on a ledge beside it, over a drop under its centre,
        # would start in mid-air: its bottom must be within tine reach of the floor
        if not on_bed and bot - zb > MAX_TINE_GAP - VGAP:
            return None
        b = 0.0 if on_bed else bot + VGAP
        t = top - VGAP
        if t - b < MIN_FIN_H:
            return None
        return (b, t, on_bed, zt, zb)

    def fin_on_line(self, a, b, faces, kind="inner"):
        """walls along the segment a-b, under the region with these faces."""
        a = np.asarray(a, float)
        b = np.asarray(b, float)
        L = np.linalg.norm(b - a)
        if L < 0.5:
            return
        u = (b - a) / L
        v = np.array([-u[1], u[0]])
        n = int(L / STEP)
        if n < 2:
            return
        s = (np.arange(n) + 0.5) * L / n
        h = L / n / 2
        pts = []
        for si in s:
            pts += self.probes(a + si * u, u, v, (-h - CLEARANCE, 0.0, h + CLEARANCE))
        cols = self.P.columns(np.array(pts))
        k = len(pts) // n
        slabs = [self.slab(cols[i * k:(i + 1) * k], faces) for i in range(n)]
        # runs of good slabs
        i = 0
        while i < n:
            if slabs[i] is None:
                i += 1
                continue
            j = i
            while j + 1 < n and slabs[j + 1] is not None and \
                    abs(slabs[j + 1][3] - slabs[j][3]) < 2.0 and \
                    abs(slabs[j + 1][0] - slabs[j][0]) < 2.0:
                j += 1
            self.make_fin(a, u, v, s[i:j + 1], h, slabs[i:j + 1], faces,
                          lo=s[i] - h, hi=s[j] + h, kind=kind)
            i = j + 1

    def refine_end(self, a, u, v, s_in, s_out, faces, sl):
        """move a wall end outward from s_in toward s_out while the end slab's whole
        height keeps its gap from the part."""
        sgn = 1.0 if s_out > s_in else -1.0
        zm = 0.5 * (sl[0] + sl[1])
        need_lo = sl[0] if sl[2] else sl[0] - VGAP   # air needed below the wall...
        need_hi = sl[1] + VGAP                       # ...and above it
        ok, bad = s_in, s_out
        for _ in range(6):
            mid = 0.5 * (ok + bad)
            p = a + mid * u
            pts = self.probes(p, u, v, (0.0, sgn * CLEARANCE))
            cols = self.P.columns(np.array(pts))
            ivs = [free_interval(c, zm) for c in cols]
            good = region_hit(cols[0], faces)[0] is not None and \
                all(f is not None and f[0] <= need_lo + 1e-3 and f[1] >= need_hi - 1e-3
                    for f in ivs)
            if good:
                ok = mid
            else:
                bad = mid
        return ok

    @staticmethod
    def profile(s, h, slabs, lo, hi):
        """the wall's outline in (along, z): its top under the ceiling, its bottom
        on the floor, as few straight edges as keep it inside the slabs."""
        n = len(s)
        top = [(lo, slabs[0][1])]
        bot = [(lo, slabs[0][0])]
        for i in range(n):
            top.append((s[i], slabs[i][1]))
            bot.append((s[i], slabs[i][0]))
            if i + 1 < n:
                top.append((s[i] + h, min(slabs[i][1], slabs[i + 1][1])))
                bot.append((s[i] + h, max(slabs[i][0], slabs[i + 1][0])))
        top.append((hi, slabs[-1][1]))
        bot.append((hi, slabs[-1][0]))
        top = one_sided(np.array(top), OUTLINE_TOL, below=True)
        bot = one_sided(np.array(bot), OUTLINE_TOL, below=False)
        ring = [tuple(p) for p in top] + [tuple(p) for p in bot[::-1]]
        prof = Polygon(ring).buffer(0)
        if prof.is_empty:
            return None
        if prof.geom_type != "Polygon":
            prof = max(prof.geoms, key=lambda g: g.area)
        return prof

    @staticmethod
    def top_at(prof, si):
        line = LineString([(si, -1), (si, 1e4)]).intersection(prof)
        return line.bounds[3] if not line.is_empty else None

    @staticmethod
    def bot_at(prof, si):
        line = LineString([(si, -1), (si, 1e4)]).intersection(prof)
        return line.bounds[1] if not line.is_empty else None

    def make_fin(self, a, u, v, s, h, slabs, faces, lo, hi, kind):
        lo = self.refine_end(a, u, v, lo + h, lo - h, faces, slabs[0])
        hi = self.refine_end(a, u, v, hi - h, hi + h, faces, slabs[-1])
        if hi - lo < 0.8:
            return
        prof = self.profile(s, h, slabs, lo, hi)
        if prof is None:
            return
        H = prof.bounds[3] - prof.bounds[1]
        r = min(TOP_ROUND, 0.3 * (hi - lo), 0.35 * H)
        if r > 0.15:
            rounded = prof.buffer(-r, quad_segs=2).buffer(r, quad_segs=2)
            if not rounded.is_empty:
                zlow = max(sl[0] for sl in slabs) + r + 0.05
                keep = prof.intersection(box(lo - 1, -1, hi + 1, zlow))
                prof2 = unary_union([rounded, keep]).buffer(0)
                if prof2.geom_type == "Polygon" and prof2.area > 0.6 * prof.area:
                    prof = prof2
        self.pending.append(dict(a=a, u=u, prof=prof, lo=lo, hi=hi, r=r, faces=faces,
                                 t=self.t, kind=kind, slot_at=self.slot_at))

    def finish_region(self, branch):
        """branch the region's walls into a tree, then cut each clear of the part
        and give it its tines and feet."""
        walls, self.pending = self.pending, []
        if branch:
            cut = branch_walls(walls)
        else:
            cut = [(w, w["prof"], []) for w in walls]
        for w, prof, cols in cut:
            self.t = w["t"]
            self.emit(w["a"], w["u"], prof, w["faces"], w["r"], cols, w["kind"], w.get("slot_at"))

    def emit(self, a, u, prof, faces, r, foot_pts, kind="inner", slot_at=None):
        prof = self.clear_profile(a, u, prof)
        if prof is None:
            return
        prof = prof.simplify(0.005)
        lo, hi = prof.bounds[0], prof.bounds[2]
        self.fins.append(dict(o=a.tolist(), u=u.tolist(), t=self.t,
                              poly=[list(map(float, c)) for c in prof.exterior.coords[:-1]]))
        fi = len(self.fins) - 1
        if kind == "key" and lo + KEY_SLOT_W <= slot_at <= hi - KEY_SLOT_W:
            # the slot: vertical, at the opening's centre, in the face toward -Y
            # (the wall's local +normal is (u.y, -u.x))
            side = 1.0 if u[0] > 0 else -1.0       # normal . (0, -1) = u.x
            self.fins[-1]["slot"] = dict(s=float(slot_at), w=KEY_SLOT_W, d=KEY_SLOT_D, side=side)
        n_boxes = len(self.boxes)
        t_ = min(self.t, CONTACT_W)

        # contact tines on top, on the flat crest between the rounded corners
        rr = r if r > 0.15 else 0.0
        c0, c1 = lo + rr + TINE_W / 2 + 0.05, hi - rr - TINE_W / 2 - 0.05
        if c1 - c0 < 0.1:
            ts = [0.5 * (lo + hi)]
        else:
            m = max(1, int(round((c1 - c0) / TOP_TINE_PITCH)) + 1)
            ts = [0.5 * (c0 + c1)] if m == 1 else list(np.linspace(c0, c1, m))
        cols = self.P.columns(np.array([a + t * u for t in ts]))
        for t, col in zip(ts, cols):
            i, zt = region_hit(col, faces)
            ft = self.top_at(prof, t)
            if i is not None and ft is not None and 0 < zt - ft <= MAX_TINE_GAP:
                self.box(a, u, t, (ft - 0.1, zt + 0.05), TINE_W, t_, fi)
        # contact tines underneath, where the wall stands on the part: along its
        # bottom, and under each post
        bs = sorted(set([round(x, 3) for x in ts] +
                        [round(min(max(c, lo + 0.4), hi - 0.4), 3) for c in foot_pts]))
        bs = [x for k, x in enumerate(bs) if k == 0 or x - bs[k - 1] > TINE_W + 0.2]
        cols = self.P.columns(np.array([a + t * u for t in bs]))
        for t, col in zip(bs, cols):
            fb = self.bot_at(prof, t)
            if fb is None or fb <= 1e-3:
                continue
            f = free_interval(col, fb + 1e-3)
            if f is not None and 0 < fb - f[0] <= MAX_TINE_GAP:
                self.box(a, u, t, (f[0] - 0.05, fb + 0.1), TINE_W, t_, fi)
        # wall tines at ends that stop beside the part, on whole layers
        for end, sgn in ((lo, -1.0), (hi, 1.0)):
            fb = self.bot_at(prof, end - sgn * 0.05)
            ft = self.top_at(prof, end - sgn * 0.05)
            if fb is None or ft is None:
                continue
            zs = [on_grid(fb + LAYER * (1 + BASE_TINE_EVERY * k)) for k in range(TINES_NEAR_BASE)]
            z = zs[-1] + LAYER * UPPER_TINE_EVERY
            while z < ft - 0.3:
                zs.append(z)
                z += LAYER * UPPER_TINE_EVERY
            zs = [z for z in zs if z + TINE_H <= ft - 0.1]
            if not zs:
                continue
            # the wall's real edge at each tine's height (branches and the clearance
            # pass leave the end uneven)
            edges = []
            for z in zs:
                seg = LineString([(lo - 1, z + TINE_H / 2), (hi + 1, z + TINE_H / 2)]).intersection(prof)
                edges.append(None if seg.is_empty else (seg.bounds[2] if sgn > 0 else seg.bounds[0]))
            keep = [k for k, e in enumerate(edges) if e is not None]
            if not keep:
                continue
            zs = [zs[k] for k in keep]
            edges = [edges[k] for k in keep]
            o = np.array([[a[0] + (e - sgn * 0.05) * u[0], a[1] + (e - sgn * 0.05) * u[1],
                           z + TINE_H / 2] for e, z in zip(edges, zs)])
            d = np.tile([sgn * u[0], sgn * u[1], 0.0], (len(zs), 1))
            dist = self.P.horizontal(o, d) - 0.05
            for z, e, dd in zip(zs, edges, dist):
                if dd <= CLEARANCE + 0.15:
                    # 0.3 mm into the wall: its end may slope where it branches
                    s0, s1 = (e - 0.3, e + dd + 0.05) if sgn > 0 else (e - dd - 0.05, e + 0.3)
                    c = 0.5 * (s0 + s1)
                    self.box(a, u, c, (z, z + TINE_H), s1 - s0, min(TINE_W, self.t), fi)
        # a wall with no tine would print loose: drop it
        if not any(b["fin"] == fi for b in self.boxes[n_boxes:]):
            self.fins.pop()
            return
        # flared foot under each stretch of the wall that stands on the plate
        bed = prof.intersection(box(lo - 1, -1, hi + 1, 0.005))
        for g in getattr(bed, "geoms", [bed]):
            if g.is_empty or g.geom_type != "Polygon":
                continue
            b0, b1 = g.bounds[0], g.bounds[2]
            c = a + 0.5 * (b0 + b1) * u
            ra = 0.5 * (b1 - b0) + BASE_FLARE
            ell = affinity.scale(Point(0, 0).buffer(1.0, 24), ra, BASE_W / 2)
            ell = affinity.rotate(ell, math.degrees(math.atan2(u[1], u[0])), origin=(0, 0))
            ell = affinity.translate(ell, c[0], c[1])
            self.bases.append(dict(poly=ell, fin=fi))

    def fin_points(self, a, u, prof):
        """points over a wall's two faces and its edges, with their (s, z)."""
        v3 = np.array([u[1], -u[0], 0.0])
        x0, z0, x1, z1 = prof.bounds
        S, Z = np.meshgrid(np.arange(x0, x1 + 0.2, 0.2), np.arange(z0, z1 + 0.2, 0.2))
        inside = contains_xy(prof, S, Z)
        sz = [np.column_stack([S[inside], Z[inside]])]
        ring = prof.exterior
        k = max(8, int(ring.length / 0.1))
        sz.append(np.array([ring.interpolate(j * ring.length / k).coords[0] for j in range(k)]))
        sz = np.vstack(sz)
        pts, back = [], []
        for off in (-self.t / 2, 0.0, self.t / 2):
            P3 = np.column_stack([a[0] + sz[:, 0] * u[0], a[1] + sz[:, 0] * u[1], sz[:, 1]]) + off * v3
            pts.append(P3)
            back.append(sz)
        return np.vstack(pts), np.vstack(back)

    def clear_profile(self, a, u, prof):
        """cut a wall back wherever the part comes nearer than its gap: small details
        such as thread crests can slip between the column probes."""
        for _ in range(6):
            pts, sz = self.fin_points(a, u, prof)
            d = self.P.clearance(pts)
            bad = d < CLEARANCE - 0.01
            if not bad.any():
                return prof
            r = np.maximum(CLEARANCE - d[bad] + 0.15, 0.2)
            cut = unary_union([Point(*q).buffer(rr, quad_segs=2) for q, rr in zip(sz[bad], r)])
            prof = prof.difference(cut).buffer(0)
            if prof.is_empty:
                return None
            if prof.geom_type != "Polygon":
                prof = max(prof.geoms, key=lambda g: g.area)
            if prof.area < 0.5 or prof.bounds[2] - prof.bounds[0] < 0.8:
                return None
        return None

    def box(self, a, u, s, zr, along, across, fin):
        p = a + s * u
        # a tine must reach the part
        ang = math.atan2(u[1], u[0])
        R = np.array([[math.cos(ang), -math.sin(ang)], [math.sin(ang), math.cos(ang)]])
        corners = []
        for ex in (-along / 2, 0.0, along / 2):
            for ey in (-across / 2, 0.0, across / 2):
                for z in (zr[0], zr[1]):
                    xy = p + R @ np.array([ex, ey])
                    corners.append([xy[0], xy[1], z])
        if (self.P.clearance(corners) <= 0.005).sum() < 2:   # more than a point contact
            return
        # and its contact corners really reach the surface (the sign of the distance
        # is unreliable where the mesh has seams, as in modelled threads)
        cz = [c for c in corners if c[2] in (zr[0], zr[1])]
        if self.P.pq.on_surface(np.array(cz))[1].min() > 0.06:
            return
        self.boxes.append(dict(c=[float(p[0]), float(p[1]), float(0.5 * (zr[0] + zr[1]))],
                               size=[float(along), float(across), float(zr[1] - zr[0])],
                               u=[float(u[0]), float(u[1])], fin=fin))


def branch_walls(walls):
    """make a region's walls a tree: (wall, outline, post positions) for each piece.

    The points where walls cross (or meet at a corner) are the nodes. A few of them
    are posts, which stand on the floor and branch out from BRANCH_D below the
    ceiling. Every other point of a wall may hang at 45 degrees from a node, so the
    lowest a node's material can start is its shortest path, along the walls, to a
    post's branching height. Posts are added, worst gap first,
    until the band under the ceiling (TOP_BAND) is unbroken. Walls shorter than
    ARCH_MIN_FIN stay solid and act as posts along their whole length."""
    FB, FT = FinMaker.bot_at, FinMaker.top_at
    if not walls:
        return []
    tall = [w["prof"].bounds[3] - w["prof"].bounds[1] >= ARCH_MIN_FIN and
            w["hi"] - w["lo"] >= 2 * POST_W + 1.0 for w in walls]
    if not any(tall):
        return [(w, w["prof"], []) for w in walls]
    W = len(walls)
    segs = [LineString([w["a"] + w["lo"] * w["u"], w["a"] + w["hi"] * w["u"]]) for w in walls]

    def s_of(i, pt):
        w = walls[i]
        return float(min(max(np.dot(pt - w["a"], w["u"]), w["lo"]), w["hi"]))

    nodes = []          # dict(m={wall: s}, col=bool)
    for i in range(W):
        for j in range(i + 1, W):
            if abs(float(np.cross(walls[i]["u"], walls[j]["u"]))) < 0.2:
                continue
            if segs[i].distance(segs[j]) > 0.3:   # walls that do not overlap hold nothing
                continue
            x = segs[i].intersection(segs[j])
            crossing = not x.is_empty and x.geom_type == "Point"
            if crossing:
                pt = np.array([x.x, x.y])
            else:
                pi, pj = nearest_points(segs[i], segs[j])
                pt = np.array([0.5 * (pi.x + pj.x), 0.5 * (pi.y + pj.y)])
            si, sj = s_of(i, pt), s_of(j, pt)
            # a real crossing lies inside both walls; walls that only meet at an end
            # share a corner, not a 0.8 mm square
            crossing = crossing and all(walls[k]["lo"] + 0.4 <= sk <= walls[k]["hi"] - 0.4
                                        for k, sk in ((i, si), (j, sj)))
            nodes.append(dict(m={i: si, j: sj}, col=False, x=crossing))
    on = [[] for _ in range(W)]
    for k, n in enumerate(nodes):
        for i in n["m"]:
            on[i].append(k)
    for i in range(W):          # a wall that meets no other stands on its own ends
        if tall[i] and not on[i]:
            w = walls[i]
            for sv in (w["lo"] + POST_W / 2, w["hi"] - POST_W / 2):
                nodes.append(dict(m={i: sv}, col=True))
                on[i].append(len(nodes) - 1)

    def hw(k, i):
        n = nodes[k]
        if n["col"]:
            return POST_W / 2
        return 0.4 if n.get("x") else 0.0     # a real crossing holds a 0.8 mm square

    bcache = {}

    def bottom(i, sv):
        key = (i, round(sv, 4))
        if key not in bcache:
            x0, _, x1, _ = walls[i]["prof"].bounds
            bcache[key] = FB(walls[i]["prof"], min(max(sv, x0 + 0.01), x1 - 0.01))
        return bcache[key]

    tcache = {}

    def top(i, sv):
        key = (i, round(sv, 4))
        if key not in tcache:
            x0, _, x1, _ = walls[i]["prof"].bounds
            tcache[key] = FT(walls[i]["prof"], min(max(sv, x0 + 0.01), x1 - 0.01))
        return tcache[key]

    def solve():
        """lowest height each node's material may start at. Posts (and solid walls)
        stand on the floor, but branch out only from BRANCH_D below the ceiling."""
        import heapq
        z = [math.inf] * len(nodes)
        for k, n in enumerate(nodes):
            src, tops = [], []
            for i, sv in n["m"].items():
                if n["col"] or not tall[i]:
                    b = bottom(i, sv)
                    if b is not None:
                        src.append(b)
                t = top(i, sv)
                if t is not None:
                    tops.append(t)
            if src:
                z[k] = max(min(src), (min(tops) if tops else -math.inf) - BRANCH_D)
        heap = [(z[k], k) for k in range(len(nodes)) if z[k] < math.inf]
        heapq.heapify(heap)
        order = {i: sorted(on[i], key=lambda k: nodes[k]["m"][i]) for i in range(W)}
        pos = {}
        for i, ks in order.items():
            for idx, k in enumerate(ks):
                pos[(k, i)] = idx
        while heap:
            zk, k = heapq.heappop(heap)
            if zk > z[k]:
                continue
            for i, sv in nodes[k]["m"].items():
                if not tall[i]:
                    continue
                ks = order[i]
                idx = pos[(k, i)]
                for nb in (idx - 1, idx + 1):
                    if 0 <= nb < len(ks):
                        k2 = ks[nb]
                        d = abs(nodes[k2]["m"][i] - sv)
                        c = zk + max(0.0, d - hw(k, i))
                        if c < z[k2] - 1e-9:
                            z[k2] = c
                            heapq.heappush(heap, (c, k2))
        return z

    def env(i, z, svals):
        """lowest height the wall's material may start at, along it: hanging at
        45 degrees from its nodes, and down to the floor across its posts."""
        e = np.full(len(svals), math.inf)
        for k in on[i]:
            sk = nodes[k]["m"][i]
            if nodes[k]["col"] or not tall[i]:
                b = bottom(i, sk)
                if b is not None:
                    e = np.where(np.abs(svals - sk) <= hw(k, i) + 1e-6, np.minimum(e, b), e)
            if z[k] == math.inf:
                continue
            e = np.minimum(e, z[k] + np.maximum(0.0, np.abs(svals - sk) - hw(k, i)))
        return e

    samples = {}
    for i in range(W):
        if not tall[i]:
            continue
        w = walls[i]
        sv = np.append(np.arange(w["lo"] + 0.05, w["hi"], 0.5), w["hi"] - 0.05)
        lim, keep = [], []
        for x in sv:
            tp, bt = FT(w["prof"], x), FB(w["prof"], x)
            if tp is None:
                continue
            keep.append(x)
            lim.append(max(tp - TOP_BAND, bt))
        samples[i] = (np.array(keep), np.array(lim))
    tries = [0] * W
    t_start = time.time()
    if DEBUG_BRANCH:
        log(f"    branch: {W} walls, {sum(tall)} tall, {len(nodes)} nodes")
    for it in range(400):
        if DEBUG_BRANCH and it % 10 == 0:
            log(f"    it {it}: {len(nodes)} nodes, {sum(n['col'] for n in nodes)} posts, "
                f"{sum(tall)} tall, {time.time() - t_start:.1f}s")
        z = solve()
        added = False
        settled = {k for k, n in enumerate(nodes) if n["col"]}   # posts z already counts
        for i, (sv, lim) in samples.items():
            if not tall[i] or not len(sv):
                continue
            v = env(i, z, sv) - lim
            m = int(np.argmax(v))
            if v[m] <= 0.05:
                continue
            if DEBUG_BRANCH:
                log(f"    wall {i} s {sv[m]:.2f} over by {v[m]:.2f} "
                    f"cols {[round(nodes[k]['m'][i], 2) for k in on[i] if nodes[k]['col']]}")
            w = walls[i]
            sw = float(sv[m])
            if any(nodes[k]["col"] and abs(nodes[k]["m"][i] - sw) <= POST_W / 2 + 0.3
                   for k in on[i] if k not in settled):
                added = True             # a post set this round may already help
                continue
            if any(nodes[k]["col"] and abs(nodes[k]["m"][i] - sw) <= POST_W / 2 + 0.3
                   for k in on[i]) or not np.isfinite(v[m]) and tries[i] > 3:
                if DEBUG_BRANCH:
                    log(f"    wall {i} kept solid at s {sw:.2f}, over by {v[m]:.2f}, "
                        f"lim {lim[m]:.2f} env {env(i, z, sv[m:m+1])[0]:.2f}")
                    for k in on[i]:
                        log(f"      node {k} s {nodes[k]['m'][i]:.2f} col {nodes[k]['col']} "
                            f"z {z[k]:.2f} members {[(j, round(x, 2), tall[j]) for j, x in nodes[k]['m'].items()]} "
                            f"bot {[bottom(j, x) for j, x in nodes[k]['m'].items()]} "
                            f"top {[top(j, x) for j, x in nodes[k]['m'].items()]}")
                tall[i] = False          # cannot be helped: keep this wall solid
                for k in on[i]:
                    nodes[k]["col"] = True
                added = True
                continue
            tries[i] += 1
            cand = [k for k in on[i] if not nodes[k]["col"] and abs(nodes[k]["m"][i] - sw) <= 2.5]
            if cand:
                k = min(cand, key=lambda k: abs(nodes[k]["m"][i] - sw))
                nodes[k]["col"] = True
            else:
                sc = min(max(sw, w["lo"] + POST_W / 2), w["hi"] - POST_W / 2)
                nodes.append(dict(m={i: sc}, col=True))
                on[i].append(len(nodes) - 1)
            added = True
        if not added:
            break
    z = solve()
    out = []
    for i, w in enumerate(walls):
        cols = [nodes[k]["m"][i] for k in on[i] if nodes[k]["col"]]
        if not tall[i]:
            out.append((w, w["prof"], [nodes[k]["m"][i] for k in on[i]]))
            continue
        sv = np.arange(w["lo"] - 0.02, w["hi"] + 0.05, 0.05)
        corners = [nodes[k]["m"][i] + sg * hw(k, i) for k in on[i] for sg in (-1, 1)]
        sv = np.unique(np.concatenate([sv, [c for c in corners if sv[0] < c < sv[-1]]]))
        e = env(i, z, sv)
        e = np.minimum(e, 1e4)
        e = one_sided(np.column_stack([sv, e]), 0.03, below=False)
        top = w["prof"].bounds[3] + 1
        e[:, 1] = np.minimum(e[:, 1], top)
        allowed = Polygon([tuple(p) for p in e] + [(sv[-1], top), (sv[0], top)]).buffer(0)
        cut = w["prof"].intersection(allowed)
        for g in getattr(cut, "geoms", [cut]):
            if g.geom_type == "Polygon" and g.area > 0.5:
                out.append((w, g, [c for c in cols if g.bounds[0] <= c <= g.bounds[2]]))
    return out


def frame(g):
    """long direction, short direction, centre, length and width of a footprint."""
    rect = g.minimum_rotated_rectangle
    ex = np.array(rect.exterior.coords)
    e1, e2 = ex[1] - ex[0], ex[2] - ex[1]
    l1, l2 = np.linalg.norm(e1), np.linalg.norm(e2)
    if l1 < 1e-6 or l2 < 1e-6:
        return None
    if l1 >= l2:
        ulong, L, W = e1 / l1, l1, l2
    else:
        ulong, L, W = e2 / l2, l2, l1
    vshort = np.array([-ulong[1], ulong[0]])
    return ulong, vshort, np.array(rect.centroid.coords[0]), L, W


def clip(p, q, area):
    out = []
    seg = LineString([p, q]).intersection(area)
    for g in getattr(seg, "geoms", [seg]):
        if g.geom_type == "LineString" and g.length > 0.8:
            cs = np.array(g.coords)
            out.append((cs[0], cs[-1]))
    return out


def beside_part_wall(P, p, q, inside, faces):
    """is the part's wall standing just past the outline segment p-q (on the side away
    from `inside`), up to the ceiling? Then that edge of the ceiling is held, and a
    support wall there would only stick to the part."""
    p, q = np.asarray(p, float), np.asarray(q, float)
    L = np.linalg.norm(q - p)
    if L < 1e-6:
        return False
    u = (q - p) / L
    n = np.array([u[1], -u[0]])
    mid = 0.5 * (p + q)
    if inside.contains(Point(*(mid + 0.2 * n))):
        n = -n                              # point n away from the area
    k = max(2, int(L / 1.0))
    ts = (np.arange(k) + 0.5) / k * L
    at = np.array([p + t * u for t in ts])
    d0 = FIN_T / 2 + CLEARANCE + ADJ_PROBE
    cols = P.columns(np.vstack([at, at + d0 * n, at + (d0 + 0.8) * n]))
    held = 0
    for j in range(k):
        _, zt = region_hit(cols[j], faces)
        if zt is None:
            continue
        # solid part 1 mm below the ceiling, just past the wall's gap
        held += any(free_interval(c, zt - 1.0) is None and len(c) % 2 == 0
                    for c in (cols[k + j], cols[2 * k + j]))
    return held >= 0.6 * k


def shell_walls(need, air, P=None, faces=None):
    """wall lines (a, b, kind) of a hollow shell under a footprint: its outline,
    inner walls where the ceiling would bridge too far, and, under tall shells,
    cross walls every STATION."""
    lines = []
    for g in getattr(need, "geoms", [need]):
        if g.geom_type != "Polygon" or g.area < 0.5:
            continue
        fr = frame(g)
        if fr is None:
            continue
        ulong, vshort, c, L, W = fr
        if W < SHELL_MIN_W:     # too narrow to hollow: one wall down the middle
            lines += [(p, q, "outline") for p, q in
                      clip(c - (L / 2 + 1) * ulong, c + (L / 2 + 1) * ulong, g.buffer(0.5))]
            continue
        inset = g.buffer(-(FIN_T / 2 + CLEARANCE + 0.05), join_style=2)
        for poly in getattr(inset, "geoms", [inset]):
            if poly.geom_type != "Polygon" or poly.area < 0.3:
                continue
            poly = poly.simplify(0.4)
            for ring in [poly.exterior] + list(poly.interiors):
                cs = np.array(ring.coords)
                for p, q in zip(cs[:-1], cs[1:]):
                    if np.linalg.norm(q - p) > 0.8:
                        if P is not None and beside_part_wall(P, p, q, poly, faces):
                            continue
                        lines.append((p, q, "outline"))
        reach = g.buffer(-0.05)
        n = int(math.ceil(W / WALL_PITCH))
        for i in range(1, n):
            p = c + (i * W / n - W / 2) * vshort
            lines += [(a, b, "inner") for a, b in
                      clip(p - (L / 2 + 1) * ulong, p + (L / 2 + 1) * ulong, reach)]
        if air > STATION_MIN_H:
            m = int(math.ceil(L / STATION))
            for j in range(1, m):
                p = c + (j * L / m - L / 2) * ulong
                lines += [(a, b, "cross") for a, b in
                          clip(p - (W / 2 + 1) * vshort, p + (W / 2 + 1) * vshort, reach)]
    return lines


def hole_walls(need):
    """one thin wall along the axis of a horizontal hole."""
    out = []
    for g in getattr(need, "geoms", [need]):
        if g.geom_type != "Polygon" or g.area < 0.3:
            continue
        fr = frame(g)
        if fr is None:
            continue
        ulong, vshort, c, L, W = fr
        for p, q in clip(c - (L / 2 + 1) * ulong, c + (L / 2 + 1) * ulong, g.buffer(0.3)):
            out.append((p, q, "hole"))
    return out


def thread_keepout(path):
    """(footprint, z range) of each threaded hole, grown by a millimetre: no support
    goes in a thread."""
    out = []
    if not path:
        return out
    for h in json.load(open(path))["holes"]:
        r = h["major"] / 2 + 1.0
        c0, c1 = h["centre"]
        if h["axis"] == "Z":
            z0, z1 = sorted((h["face"], h["face"] - h["out"] * (h["depth"] + 1.0)))
            out.append((Point(c0, c1).buffer(r), z0 - 1.0, z1 + 1.0))
        else:
            a0, a1 = sorted((h["face"] + h["out"] * 1.0, h["face"] - h["out"] * (h["depth"] + 1.0)))
            fp = box(a0, c0 - r, a1, c0 + r) if h["axis"] == "X" else box(c0 - r, a0, c0 + r, a1)
            out.append((fp, c1 - r, c1 + r))
    return out


def key_plate(F, need, faces):
    """a wall KEY_T thick across a round opening, just inside its mouth, with the
    screwdriver slot at the opening's centre."""
    x0, y0, x1, y1 = need.bounds
    y = y0 + CLEARANCE + KEY_T / 2 + 0.1
    t_old = F.t
    F.t = KEY_T
    F.slot_at = (need.centroid.x - (x0 - 1.0))     # along the wall, from its start
    F.fin_on_line((x0 - 1.0, y), (x1 + 1.0, y), faces, "key")
    F.t, F.slot_at = t_old, None


def main(src, dst, threads=None, key_slots=False):
    t0 = time.time()
    P = Part(src)
    regions = overhang_regions(P)
    keep_out = thread_keepout(threads)
    log(f"{len(regions)} overhang regions")
    F = FinMaker(P)
    report, holes = [], []
    todo = []
    for R in regions:
        need = needs_support(P, R)
        for fp, z0, z1 in keep_out:
            if R["zmin"] < z1 and R["zmax"] > z0:
                need = need.difference(fp)
        if need.is_empty or need.area < 1.0:
            continue
        pc = need.representative_point()
        col = P.columns([[pc.x, pc.y]])[0]
        i, zt = region_hit(col, R["faces"])
        fi = free_interval(col, zt - 1e-4) if zt is not None else None
        air = (zt - fi[0]) if fi is not None else (R["zmin"])
        hole = zt is not None and R["flat"] < 0.5 and fi is not None and fi[0] > 0 \
            and air <= HOLE_MAX
        if hole and air <= HOLE_OK:
            holes.append(dict(z=round(zt, 2), across=round(air, 2), support=False))
            log(f"  region z {R['zmin']:.2f}: horizontal hole {air:.1f} mm, prints unsupported")
            continue
        cand = key_slots and R["flat"] < 0.5 and need.bounds[3] <= REAR_WALL_Y
        todo.append(dict(R=R, need=need, zt=zt, air=air, hole=hole, cand=cand, keyed=False,
                         skip=False))
    # key plates: in each rear-wall opening, the largest supported ceiling (its bore)
    # gets the plate, and the shallow steps in front of it (counterbores at the mouth,
    # about a millimetre of overhang) are left free for the screwdriver
    cands = [t for t in todo if t["cand"]]
    for t in cands:
        x0, y0, x1, y1 = t["need"].bounds
        same = [u for u in cands if u["need"].bounds[0] < x1 and u["need"].bounds[2] > x0 and
                u["R"]["zmin"] < t["R"]["zmax"] + 3 and u["R"]["zmax"] > t["R"]["zmin"] - 3]
        if max(same, key=lambda u: u["need"].area) is t:
            t["keyed"] = True
            for u in same:
                if u is not t and u["need"].bounds[3] <= y0 + 0.5:
                    u["skip"] = True
    for t in todo:
        R, need, zt, air, hole, keyed = t["R"], t["need"], t["zt"], t["air"], t["hole"], t["keyed"]
        if t["skip"]:
            log(f"  region z {R['zmin']:.2f}: mouth of a keyed opening, left free")
            continue
        nf = len(F.fins)
        if keyed:
            key_plate(F, need, R["faces"])
        if hole:
            F.t = HOLE_FIN_T
            for a, b, kind in hole_walls(need):
                F.fin_on_line(a, b, R["faces"], kind)
            F.finish_region(branch=False)
            holes.append(dict(z=round(zt, 2), across=round(air, 2), support=True,
                              fins=len(F.fins) - nf))
        else:
            F.t = FIN_T
            for a, b, kind in shell_walls(need, air, P, R["faces"]):
                F.fin_on_line(a, b, R["faces"], kind)
            F.finish_region(branch=False)
        report.append(dict(z=round(R["zmin"], 2), area=round(R["fp"].area, 1),
                           need=round(need.area, 1), hole=bool(hole), fins=len(F.fins) - nf,
                           key=bool(keyed and any("slot" in f for f in F.fins[nf:]))))
        log(f"  region z {R['zmin']:.2f}-{R['zmax']:.2f} area {R['fp'].area:.1f} "
            f"needs {need.area:.1f}{' (hole %.1f mm)' % air if hole else ''} "
            f"-> {len(F.fins) - nf} walls")
    # feet: one outline per touching group, kept clear of the part near the plate
    bases = []
    if F.bases:
        keep_out = unary_union([P.section(z) for z in (0.02, BASE_T / 2, BASE_T, BASE_T + VGAP)])
        keep_out = keep_out.buffer(CLEARANCE + 0.03)   # + the outline's simplification
        feet = unary_union([b["poly"] for b in F.bases]).difference(keep_out).buffer(0)
        for g in getattr(feet, "geoms", [feet]):
            if g.geom_type == "Polygon" and g.area > 1.0:
                g = g.simplify(0.02)
                bases.append(dict(outer=[list(c) for c in g.exterior.coords[:-1]],
                                  holes=[[list(c) for c in r.coords[:-1]] for r in g.interiors],
                                  h=BASE_T))
    out = dict(spec=dict(layer=LAYER, first_layer=FIRST_LAYER, clearance=CLEARANCE, vgap=VGAP,
                         tine_h=TINE_H, tine_w=TINE_W, fin_t=FIN_T, hole_fin_t=HOLE_FIN_T,
                         wall_pitch=WALL_PITCH, station=STATION, base_t=BASE_T,
                         key_t=KEY_T, key_slot=[KEY_SLOT_W, KEY_SLOT_D],
                         tines_near_base=TINES_NEAR_BASE,
                         upper_tine_every_layers=UPPER_TINE_EVERY),
               fins=F.fins, tines=F.boxes, bases=bases, regions=report, holes=holes)
    with open(dst, "w") as f:
        json.dump(out, f)
    log(f"{len(F.fins)} walls, {len(F.boxes)} tines, {len(bases)} feet in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    args = sys.argv[1:]
    th = args[args.index("--threads") + 1] if "--threads" in args else None
    main(args[0], args[1], threads=th, key_slots="--key-slots" in args)
