# /// script
# dependencies = ["trimesh", "numpy", "scipy", "networkx", "shapely", "embreex", "rtree", "mapbox_earcut"]
# ///
"""Measure generated fins against their part.

usage: uv run tools/check_fins.py ORIENTED.stl FINS.json [--plant]
--plant moves one wall 0.15 mm toward the part, to see the clearance check fail.

Clearance is measured with z stretched by clearance/vgap (from the JSON's spec), so
the gap above and below a wall and the sideways gap are judged alike.
"""
import json
import math
import sys

import numpy as np
import trimesh
from shapely.geometry import Point, Polygon

CLEAR_TOL = 0.03      # mesh chord + sampling allowance on the clearance
MAX_REST = 0.8        # a downward edge this close above the part rests on it (via tines)


def fin_mesh(f):
    poly = Polygon(f["poly"])
    m = trimesh.creation.extrude_polygon(poly, f["t"])
    ux, uy = f["u"]
    T = np.eye(4)
    T[:3, 0] = [ux, uy, 0]
    T[:3, 1] = [0, 0, 1]
    T[:3, 2] = [uy, -ux, 0]
    T[:3, 3] = [f["o"][0], f["o"][1], 0]
    m.apply_translation([0, 0, -f["t"] / 2])
    m.apply_transform(T)
    return m


def tine_mesh(t):
    ang = np.arctan2(t["u"][1], t["u"][0])
    T = trimesh.transformations.rotation_matrix(ang, [0, 0, 1])
    T[:3, 3] = t["c"]
    return trimesh.creation.box(extents=t["size"], transform=T)


def foot_mesh(b):
    poly = Polygon(b["outer"], b["holes"])
    return trimesh.creation.extrude_polygon(poly, b["h"])


def clearance(part, pq, pts, zs):
    """stretched distance from points to the part surface, negative inside it."""
    pts = np.asarray(pts, float).copy()
    pts[:, 2] *= zs
    part = pq._mesh
    d = np.empty(len(pts))
    for i in range(0, len(pts), 20000):
        _, dist, _ = pq.on_surface(pts[i:i + 20000])
        d[i:i + 20000] = dist
    inside = part.ray.contains_points(pts) if part.is_watertight else \
        trimesh.proximity.signed_distance(part, pts) > 0
    d[inside] *= -1
    return d


def hanging_edges(fins, part, others):
    """per wall, edges of its outline that face down flatter than 44 degrees (45,
    less the outline simplification), longer than 0.5 mm, with neither the plate,
    the part nor another support within MAX_REST below them, straight down or
    within a 45-degree cone."""
    cand = []                            # (wall, length, ray origin)
    for fi, f in enumerate(fins):
        poly = Polygon(f["poly"])
        cs = np.array(poly.exterior.coords)
        ux, uy = f["u"]
        for p, q in zip(cs[:-1], cs[1:]):
            d = q - p
            L = np.hypot(*d)
            if L < 0.5 or abs(d[1]) >= abs(d[0]) * math.tan(math.radians(44)):
                continue
            mid = 0.5 * (p + q)
            if not poly.buffer(1e-4).contains(Point(mid[0], mid[1] + 0.02)):
                continue                 # the wall lies below this edge: a top edge
            if mid[1] < 0.01:
                continue                 # on the plate
            xy = np.array(f["o"]) + mid[0] * np.array([ux, uy])
            cand.append((fi, float(L), [xy[0], xy[1], mid[1] - 1e-3]))
    if not cand:
        return []
    # an edge that starts inside another wall rests on it (the ray would only find
    # that wall's far face)
    polys = [Polygon(f["poly"]).buffer(0.02) for f in fins]
    inside_other = []
    for fi, _, (x, y, z) in cand:
        hit = False
        for k, g in enumerate(fins):
            if k == fi:
                continue
            o = np.array(g["o"]); u = np.array(g["u"])
            d = np.array([x, y]) - o
            if abs(u[0] * d[1] - u[1] * d[0]) > g["t"] / 2:
                continue
            sk = float(np.dot(d, u))
            if polys[k].contains(Point(sk, z - 0.05)):
                hit = True
                break
        inside_other.append(hit)
    o0 = np.array([c[2] for c in cand])
    below = o0[:, 2].copy()
    # straight down, and 0.3 mm out in eight directions: support within a 45-degree cone
    for off in [[0, 0]] + [[0.3 * math.cos(a), 0.3 * math.sin(a)]
                           for a in np.arange(8) * math.pi / 4]:
        o = o0 + [off[0], off[1], 0.0]
        slack = math.hypot(*off)
        for m in (part, others):
            if len(m.faces) == 0:
                continue
            hit, ir, _ = m.ray.intersects_location(o, np.tile([0, 0, -1.0], (len(o), 1)),
                                                   multiple_hits=False)
            for h, r in zip(hit, ir):
                drop = o[r, 2] - h[2]
                if drop >= slack - 0.05 or slack == 0:
                    below[r] = min(below[r], drop)
    return [(c[0], round(c[1], 2)) for c, bl, ins in zip(cand, below, inside_other)
            if bl > MAX_REST and not ins]


def surface_points(m, per_mm2=40):
    n = int(min(4000, max(200, m.area * per_mm2)))
    pts, _ = trimesh.sample.sample_surface_even(m, n)
    return np.vstack([pts, m.vertices])


def main(stl, js, plant=False):
    part = trimesh.load(stl)
    part.merge_vertices(digits_vertex=4)
    data = json.load(open(js))
    spec = data["spec"]
    zs = spec["clearance"] / spec.get("vgap", spec["clearance"])
    stretched = part.copy()
    stretched.vertices[:, 2] *= zs
    pq = trimesh.proximity.ProximityQuery(stretched)
    fins, tines, feet = data["fins"], data["tines"], data["bases"]
    if plant and fins:
        f = fins[0]
        f["poly"] = [[s, z + 0.15] for s, z in f["poly"]]
    res = {}
    # fins keep their clearance
    fin_min = []
    for f in fins:
        m = fin_mesh(f)
        fin_min.append(clearance(part, pq, surface_points(m), zs).min())
    fin_min = np.array(fin_min)
    res["fins"] = len(fins)
    res["fin clearance min (mm)"] = round(float(fin_min.min()), 3) if len(fins) else None
    res["fins closer than the clearance"] = int((fin_min < spec["clearance"] - CLEAR_TOL).sum())
    # feet keep their clearance
    foot_min = [clearance(part, pq, surface_points(foot_mesh(b), 4), zs).min() for b in feet]
    res["feet"] = len(feet)
    res["foot clearance min (mm)"] = round(float(min(foot_min)), 3) if feet else None
    res["feet closer than the clearance"] = int(sum(d < spec["clearance"] - 0.005 for d in foot_min))
    # tines touch the part and their fin
    loose_part, loose_fin, gaps = 0, 0, []
    fin_meshes = {}
    for t in tines:
        m = tine_mesh(t)
        d = clearance(part, pq, np.vstack([m.vertices, m.triangles_center]), zs)
        if d.min() > 0.01:
            loose_part += 1
        fm = fin_meshes.setdefault(t["fin"], fin_mesh(fins[t["fin"]]))
        # every tine overlaps its fin by 0.1 mm: its centre sits inside the fin
        inner = np.array(t["c"]) - 0.0
        if not fm.contains(np.vstack([m.vertices * 0.9 + m.centroid * 0.1, [m.centroid]])).any():
            loose_fin += 1
        if t["size"][2] > spec["tine_h"] + 0.05:          # vertical (top or bottom) tine
            gaps.append(t["size"][2] - 0.15)   # less the 0.1 + 0.05 overlaps
    res["tines"] = len(tines)
    res["tines not touching the part"] = loose_part
    res["tines not joined to their fin"] = loose_fin
    if gaps:
        g = np.array(gaps)
        res["contact tine gap (mm) min/median/max"] = [round(float(x), 3) for x in
                                                       (g.min(), np.median(g), g.max())]
    per_fin = np.bincount([t["fin"] for t in tines], minlength=len(fins)) if tines else np.zeros(len(fins))
    res["fins without any tine"] = int((per_fin == 0).sum())
    # wall tines are the one-layer ones (top and bottom tines span the taller gap)
    wall = [t for t in tines if abs(t["size"][2] - spec["tine_h"]) < 1e-6]
    allsup = trimesh.util.concatenate([fin_mesh(f) for f in fins] + [foot_mesh(b) for b in feet]) \
        if fins else trimesh.Trimesh()
    hang = [L for _, L in hanging_edges(fins, part, allsup)]
    res["hanging wall edges (flatter than 45 deg)"] = len(hang)
    if hang:
        res["hanging edge length max (mm)"] = max(hang)
    npts = [len(f["poly"]) for f in fins]
    if npts:
        res["outline points per wall mean/max"] = [round(float(np.mean(npts)), 1), max(npts)]
    res["foot thickness (mm)"] = sorted({round(b["h"], 3) for b in feet})
    res["wall tines"] = len(wall)
    # feet sit on the plate, 1 mm thick, only under fins that start there
    on_bed = sum(1 for f in fins if min(p[1] for p in f["poly"]) < 0.01)
    res["fins starting on the plate"] = on_bed
    res["fins standing on the part"] = len(fins) - on_bed
    if fins:
        hs = [max(p[1] for p in f["poly"]) - min(p[1] for p in f["poly"]) for f in fins]
        res["fin height max (mm)"] = round(max(hs), 2)
    print(json.dumps(res, indent=1))
    bad = res["fins closer than the clearance"] + res["feet closer than the clearance"] + loose_part + loose_fin \
        + res["fins without any tine"] + len(hang)
    print("FAILED" if bad else "OK")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2], "--plant" in sys.argv))
