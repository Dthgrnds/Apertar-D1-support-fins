# /// script
# dependencies = ["trimesh", "numpy", "scipy", "networkx", "shapely", "embreex", "rtree"]
# ///
"""Generate break-away support fins for a part standing in print orientation.

Reads an oriented mesh (z = 0 is the build plate) and writes a JSON description of
the fins, their contact tines and their flared bases, which src/supported.py turns
into solids next to the part.

Concept (from the spec):
  * thin vertical fins rise toward the overhang and stop CLEARANCE short of the part,
  * narrow contact tines, one layer tall, bridge that gap so only they touch the part,
  * fins that end beside a part wall are tied to it by tines: TINES_NEAR_BASE close
    together near the fin's base, then one every UPPER_TINE_EVERY layers,
  * fins have rounded top corners,
  * fins that start on the build plate stand on a wide elliptical foot BASE_T thick;
    fins standing on the part get no foot, only tines underneath.

usage: uv run tools/fins.py ORIENTED.stl OUT.json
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
from shapely.ops import unary_union

# ---- spec -----------------------------------------------------------------------
LAYER = 0.2             # layer height the tines are sized for
CLEARANCE = 0.2         # fin-to-part gap, every direction
TINE_H = LAYER          # tine height: one layer
TINE_W = 0.6            # tine width (spec: 0.4-0.8)
TINES_NEAR_BASE = 8     # wall tines in the fin's lowest part (spec: 7-8)
BASE_TINE_EVERY = 2     # ... one every 2 layers there
UPPER_TINE_EVERY = 5    # above that, one wall tine every 5 layers
BASE_T = 1.0            # flared foot thickness
# ---- choices the spec leaves open -----------------------------------------------
FIN_T = 0.8             # fin wall: two lines of a 0.4 mm nozzle
FIN_PITCH = 3.5         # fin-to-fin spacing under an overhang
TOP_TINE_PITCH = 2.0    # contact tines along the fin's top (and bottom)
TOP_ROUND = 1.0         # radius of the rounded top corners
BASE_FLARE = 1.5        # foot reaches this far past the fin ends
BASE_W = 2.8            # foot width across the fin: wide, yet clear of the next fin
OVERHANG_DEG = 45.0     # faces flatter than this from horizontal need support
CANTILEVER = 1.0        # a ledge this wide prints unsupported
BRIDGE_MAX = 5.0        # a ceiling held on both sides bridges this far (Hubs FDM guide)
MIN_FIN_H = 0.6         # shorter fins than this are not made
MAX_TINE_GAP = 0.8      # tines longer than this are not made
TALL = 15.0             # above this height fins run along a band, not across it...
TALL_BRACE = 12.0       # ...tied together by cross ribs this far apart
HOLE_MAX = 10.0         # a horizontal round hole this wide prints unsupported
STEP = 0.25             # sampling step along a fin
RES = 0.25              # raster step of the bridging test


def log(*a):
    print(*a, file=sys.stderr, flush=True)


class Part:
    def __init__(self, path):
        m = trimesh.load(path)
        m.merge_vertices(digits_vertex=4)
        self.m = m
        self.ray = trimesh.ray.ray_pyembree.RayMeshIntersector(m)
        self.top = m.bounds[1, 2] + 5
        self.pq = trimesh.proximity.ProximityQuery(m)
        # dense surface samples: points farther than NEAR from all of them are
        # surely more than CLEARANCE from the part, and skip the exact query
        n = int(min(3e6, m.area / 0.25 ** 2))
        samp, _ = trimesh.sample.sample_surface_even(m, n)
        self.kd = cKDTree(np.vstack([samp, m.vertices]))
        self.near = 0.6

    def clearance(self, pts):
        """distance from points to the part, negative inside it (exact near the part;
        a lower bound of at least NEAR - 0.35 elsewhere)."""
        pts = np.asarray(pts, float).reshape(-1, 3)
        dk, _ = self.kd.query(pts, distance_upper_bound=self.near)
        out = np.full(len(pts), self.near)
        close = np.nonzero(np.isfinite(dk))[0]
        for i in range(0, len(close), 5000):
            idx = close[i:i + 5000]
            out[idx] = -self.pq.signed_distance(pts[idx])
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


# ---- fins -------------------------------------------------------------------------
class FinMaker:
    def __init__(self, P):
        self.P = P
        self.fins = []
        self.boxes = []
        self.bases = []

    def probes(self, p, u, v, along):
        """points around a fin slab at p: centre, then its sides and ends, CLEARANCE out."""
        w = FIN_T / 2 + CLEARANCE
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
        b = 0.0 if on_bed else bot + CLEARANCE
        t = top - CLEARANCE
        if t - b < MIN_FIN_H:
            return None
        return (b, t, on_bed, zt, zb)

    def fin_on_line(self, a, b, faces):
        """fins along the segment a-b, under the region with these faces."""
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
                          lo=s[i] - h, hi=s[j] + h,
                          lo_open=(i > 0), hi_open=(j < n - 1))
            i = j + 1

    def refine_end(self, a, u, v, s_in, s_out, faces, sl):
        """move a fin end outward from s_in toward s_out while the end slab's whole
        height keeps CLEARANCE from the part."""
        sgn = 1.0 if s_out > s_in else -1.0
        zm = 0.5 * (sl[0] + sl[1])
        need_lo = sl[0] if sl[2] else sl[0] - CLEARANCE   # air needed below the fin...
        need_hi = sl[1] + CLEARANCE                       # ...and above it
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

    def make_fin(self, a, u, v, s, h, slabs, faces, lo, hi, lo_open, hi_open):
        lo = self.refine_end(a, u, v, lo + h, lo - h, faces, slabs[0])
        hi = self.refine_end(a, u, v, hi - h, hi + h, faces, slabs[-1])
        if hi - lo < 0.8:
            return
        rects = []
        for si, sl in zip(s, slabs):
            x0 = max(lo, si - h)
            x1 = min(hi, si + h)
            if si == s[0]:
                x0 = lo
            if si == s[-1]:
                x1 = hi
            rects.append(box(x0, sl[0], x1, sl[1]))
        prof = unary_union(rects).buffer(0.001).buffer(-0.001).simplify(0.02)
        if prof.geom_type != "Polygon":
            prof = max(prof.geoms, key=lambda g: g.area)
        H = max(sl[1] for sl in slabs) - min(sl[0] for sl in slabs)
        r = min(TOP_ROUND, 0.3 * (hi - lo), 0.35 * H)
        if r > 0.15:
            rounded = prof.buffer(-r, 8).buffer(r, 8)
            if not rounded.is_empty:
                zlow = max(sl[0] for sl in slabs) + r + 0.05
                keep = prof.intersection(box(lo - 1, -1, hi + 1, zlow))
                prof2 = unary_union([rounded, keep]).buffer(0)
                if prof2.geom_type == "Polygon" and prof2.area > 0.6 * prof.area:
                    prof = prof2.simplify(0.02)
        prof = self.clear_profile(a, u, prof)
        if prof is None:
            return
        lo, hi = prof.bounds[0], prof.bounds[2]
        self.fins.append(dict(o=a.tolist(), u=u.tolist(), t=FIN_T,
                              poly=[list(map(float, c)) for c in prof.exterior.coords[:-1]]))
        fi = len(self.fins) - 1
        n_boxes = len(self.boxes)

        def prof_top(si):
            line = LineString([(si, -1), (si, 1e4)]).intersection(prof)
            return line.bounds[3] if not line.is_empty else None

        def prof_bot(si):
            line = LineString([(si, -1), (si, 1e4)]).intersection(prof)
            return line.bounds[1] if not line.is_empty else None

        # contact tines on top and, where the fin stands on the part, underneath
        # on the flat crest, between the rounded corners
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
            ft = prof_top(t)
            if i is not None and ft is not None and 0 < zt - ft <= MAX_TINE_GAP:
                self.box(a, u, t, (ft - 0.1, zt + 0.05), TINE_W, FIN_T, fi)
            fb = prof_bot(t)
            if fb is not None and fb > 1e-3 and i is not None:
                f = free_interval(col, fb + 1e-3)
                if f is not None and 0 < fb - f[0] <= MAX_TINE_GAP:
                    self.box(a, u, t, (f[0] - 0.05, fb + 0.1), TINE_W, FIN_T, fi)
        # wall tines at ends that stop beside the part
        for end, sgn in ((lo, -1.0), (hi, 1.0)):
            fb = prof_bot(end - sgn * 0.05)
            ft = prof_top(end - sgn * 0.05)
            if fb is None or ft is None:
                continue
            zs = [fb + LAYER * (1 + BASE_TINE_EVERY * k) for k in range(TINES_NEAR_BASE)]
            z = zs[-1] + LAYER * UPPER_TINE_EVERY
            while z < ft - 0.3:
                zs.append(z)
                z += LAYER * UPPER_TINE_EVERY
            zs = [z for z in zs if z + TINE_H <= ft - 0.1]
            if not zs:
                continue
            # the fin's real edge at each tine's height (the clearance pass may have
            # cut the end back unevenly)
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
                    s0, s1 = (e - 0.1, e + dd + 0.05) if sgn > 0 else (e - dd - 0.05, e + 0.1)
                    c = 0.5 * (s0 + s1)
                    self.box(a, u, c, (z, z + TINE_H), s1 - s0, TINE_W, fi)
        # a fin with no tine would print loose: drop it
        if not any(b["fin"] == fi for b in self.boxes[n_boxes:]):
            self.fins.pop()
            return
        # flared foot under the part of the fin that stands on the plate
        bed = [si for si, sl in zip(s, slabs) if sl[2]]
        if bed:
            b0, b1 = min(bed) - h, max(bed) + h
            b0, b1 = max(b0, lo), min(b1, hi)
            c = a + 0.5 * (b0 + b1) * u
            ra = 0.5 * (b1 - b0) + BASE_FLARE
            ell = affinity.scale(Point(0, 0).buffer(1.0, 24), ra, BASE_W / 2)
            ell = affinity.rotate(ell, math.degrees(math.atan2(u[1], u[0])), origin=(0, 0))
            ell = affinity.translate(ell, c[0], c[1])
            self.bases.append(dict(poly=ell, fin=fi))

    def fin_points(self, a, u, prof):
        """points over a fin's two faces and its edges, with their (s, z)."""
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
        for off in (-FIN_T / 2, 0.0, FIN_T / 2):
            P3 = np.column_stack([a[0] + sz[:, 0] * u[0], a[1] + sz[:, 0] * u[1], sz[:, 1]]) + off * v3
            pts.append(P3)
            back.append(sz)
        return np.vstack(pts), np.vstack(back)

    def clear_profile(self, a, u, prof):
        """cut a fin back wherever the part comes nearer than CLEARANCE: small details
        such as thread crests can slip between the column probes."""
        for _ in range(6):
            pts, sz = self.fin_points(a, u, prof)
            d = self.P.clearance(pts)
            bad = d < CLEARANCE
            if not bad.any():
                return prof
            r = np.maximum(CLEARANCE - d[bad] + 0.15, 0.2)
            cut = unary_union([Point(*q).buffer(rr, 8) for q, rr in zip(sz[bad], r)])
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


def layout(piece, height):
    """fin lines (pairs of points) covering a piece of overhang footprint."""
    rect = piece.minimum_rotated_rectangle
    ex = np.array(rect.exterior.coords)
    e1, e2 = ex[1] - ex[0], ex[2] - ex[1]
    l1, l2 = np.linalg.norm(e1), np.linalg.norm(e2)
    if l1 < 1e-6 or l2 < 1e-6:
        return []
    if l1 >= l2:
        ulong, L, W = e1 / l1, l1, l2
    else:
        ulong, L, W = e2 / l2, l2, l1
    vshort = np.array([-ulong[1], ulong[0]])
    c = np.array(rect.centroid.coords[0])
    lines = []
    if L / max(W, 1e-6) >= 1.6:
        if height <= TALL:      # ribs across the band
            n = max(1, int(math.floor(L / FIN_PITCH)))
            offs = (np.arange(n) - (n - 1) / 2) * (L / n)
            for o in offs:
                p = c + o * ulong
                lines.append((p - (W / 2 + 1) * vshort, p + (W / 2 + 1) * vshort))
        else:                   # long walls along a tall band, braced by cross ribs
            n = max(1, int(round(W / FIN_PITCH)))
            offs = (np.arange(n) - (n - 1) / 2) * (W / n)
            for o in offs:
                p = c + o * vshort
                lines.append((p - (L / 2 + 1) * ulong, p + (L / 2 + 1) * ulong))
            nb = max(1, int(math.floor(L / TALL_BRACE)))
            for o in (np.arange(nb) - (nb - 1) / 2) * (L / nb):
                p = c + o * ulong
                lines.append((p - (W / 2 + 1) * vshort, p + (W / 2 + 1) * vshort))
    else:                       # a broad area: parallel fins on a common grid
        x0, y0, x1, y1 = piece.bounds
        k0 = math.floor(y0 / FIN_PITCH)
        k1 = math.ceil(y1 / FIN_PITCH)
        for k in range(k0, k1 + 1):
            y = (k + 0.5) * FIN_PITCH
            lines.append((np.array([x0 - 1, y]), np.array([x1 + 1, y])))
    out = []
    for p, q in lines:
        seg = LineString([p, q]).intersection(piece.buffer(0.5))
        for g in getattr(seg, "geoms", [seg]):
            if g.geom_type == "LineString" and g.length > 0.8:
                cs = np.array(g.coords)
                out.append((cs[0], cs[-1]))
    return out


def pieces(need):
    out = []
    for g in getattr(need, "geoms", [need]):
        if g.area < 0.5:
            continue
        rect = g.minimum_rotated_rectangle
        if g.area / max(rect.area, 1e-9) > 0.55:
            out.append(g)
            continue
        x0, y0, x1, y1 = g.bounds
        T = 15.0
        for x in np.arange(math.floor(x0 / T) * T, x1, T):
            for y in np.arange(math.floor(y0 / T) * T, y1, T):
                q = g.intersection(box(x, y, x + T, y + T))
                for qq in getattr(q, "geoms", [q]):
                    if qq.geom_type == "Polygon" and qq.area > 0.3:
                        out.append(qq)
    return out


def main(src, dst):
    t0 = time.time()
    P = Part(src)
    regions = overhang_regions(P)
    log(f"{len(regions)} overhang regions")
    F = FinMaker(P)
    report = []
    for R in regions:
        need = needs_support(P, R)
        if need.is_empty:
            continue
        pc = need.representative_point()
        col = P.columns([[pc.x, pc.y]])[0]
        i, zt = region_hit(col, R["faces"])
        height = zt if zt is not None else R["zmin"]
        if zt is not None and R["flat"] < 0.5:
            fi = free_interval(col, zt - 1e-4)
            if fi is not None and fi[0] > 0 and zt - fi[0] <= HOLE_MAX:
                log(f"  region z {R['zmin']:.2f} area {R['fp'].area:.1f}: horizontal hole, "
                    f"{zt - fi[0]:.1f} mm, prints unsupported")
                continue
        nf = len(F.fins)
        for piece in pieces(need):
            for a, b in layout(piece, height):
                F.fin_on_line(a, b, R["faces"])
        report.append(dict(z=round(R["zmin"], 2), area=round(R["fp"].area, 1),
                           need=round(need.area, 1), fins=len(F.fins) - nf))
        log(f"  region z {R['zmin']:.2f}-{R['zmax']:.2f} area {R['fp'].area:.1f} "
            f"needs {need.area:.1f} -> {len(F.fins) - nf} fins")
    # feet: one outline per touching group, kept CLEARANCE from the part near the plate
    bases = []
    if F.bases:
        keep_out = unary_union([P.section(z) for z in (0.02, 0.5, BASE_T, BASE_T + CLEARANCE)])
        keep_out = keep_out.buffer(CLEARANCE + 0.03)   # + the outline's simplification
        feet = unary_union([b["poly"] for b in F.bases]).difference(keep_out).buffer(0)
        for g in getattr(feet, "geoms", [feet]):
            if g.geom_type == "Polygon" and g.area > 1.0:
                g = g.simplify(0.02)
                bases.append(dict(outer=[list(c) for c in g.exterior.coords[:-1]],
                                  holes=[[list(c) for c in r.coords[:-1]] for r in g.interiors],
                                  h=BASE_T))
    out = dict(spec=dict(clearance=CLEARANCE, tine_h=TINE_H, tine_w=TINE_W, fin_t=FIN_T,
                         fin_pitch=FIN_PITCH, base_t=BASE_T, tines_near_base=TINES_NEAR_BASE,
                         upper_tine_every_layers=UPPER_TINE_EVERY),
               fins=F.fins, tines=F.boxes, bases=bases, regions=report)
    with open(dst, "w") as f:
        json.dump(out, f)
    log(f"{len(F.fins)} fins, {len(F.boxes)} tines, {len(bases)} feet in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
