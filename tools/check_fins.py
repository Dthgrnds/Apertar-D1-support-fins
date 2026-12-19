# /// script
# dependencies = ["trimesh", "numpy", "scipy", "networkx", "shapely", "embreex", "rtree", "mapbox_earcut"]
# ///
"""Measure generated fins against their part.

usage: uv run tools/check_fins.py ORIENTED.stl FINS.json [--plant]
--plant moves one fin 0.15 mm toward the part, to see the clearance check fail.
"""
import json
import sys

import numpy as np
import trimesh
from shapely.geometry import Polygon

CLEAR_TOL = 0.03      # mesh chord + sampling allowance on the 0.2 mm clearance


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


def clearance(part, pq, pts):
    """distance from points to the part surface, negative inside the part."""
    d = np.empty(len(pts))
    for i in range(0, len(pts), 20000):
        _, dist, _ = pq.on_surface(pts[i:i + 20000])
        d[i:i + 20000] = dist
    inside = part.ray.contains_points(pts) if part.is_watertight else \
        trimesh.proximity.signed_distance(part, pts) > 0
    d[inside] *= -1
    return d


def surface_points(m, per_mm2=40):
    n = int(min(4000, max(200, m.area * per_mm2)))
    pts, _ = trimesh.sample.sample_surface_even(m, n)
    return np.vstack([pts, m.vertices])


def main(stl, js, plant=False):
    part = trimesh.load(stl)
    part.merge_vertices(digits_vertex=4)
    pq = trimesh.proximity.ProximityQuery(part)
    data = json.load(open(js))
    fins, tines, feet = data["fins"], data["tines"], data["bases"]
    if plant and fins:
        f = fins[0]
        f["poly"] = [[s, z + 0.15] for s, z in f["poly"]]
    res = {}
    # fins keep their clearance
    fin_min = []
    for f in fins:
        m = fin_mesh(f)
        fin_min.append(clearance(part, pq, surface_points(m)).min())
    fin_min = np.array(fin_min)
    res["fins"] = len(fins)
    res["fin clearance min (mm)"] = round(float(fin_min.min()), 3) if len(fins) else None
    res["fins closer than 0.2 mm"] = int((fin_min < 0.2 - CLEAR_TOL).sum())
    # feet keep their clearance
    foot_min = [clearance(part, pq, surface_points(foot_mesh(b), 4)).min() for b in feet]
    res["feet"] = len(feet)
    res["foot clearance min (mm)"] = round(float(min(foot_min)), 3) if feet else None
    res["feet closer than 0.2 mm"] = int(sum(d < 0.2 - 0.005 for d in foot_min))
    # tines touch the part and their fin
    loose_part, loose_fin, gaps = 0, 0, []
    fin_meshes = {}
    for t in tines:
        m = tine_mesh(t)
        d = clearance(part, pq, np.vstack([m.vertices, m.triangles_center]))
        if d.min() > 0.01:
            loose_part += 1
        fm = fin_meshes.setdefault(t["fin"], fin_mesh(fins[t["fin"]]))
        # every tine overlaps its fin by 0.1 mm: its centre sits inside the fin
        inner = np.array(t["c"]) - 0.0
        if not fm.contains(np.vstack([m.vertices * 0.9 + m.centroid * 0.1, [m.centroid]])).any():
            loose_fin += 1
        if t["size"][2] > TINE_H_MIN:          # vertical (top or bottom) tine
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
    wall = [t for t in tines if abs(t["size"][2] - 0.2) < 1e-6 and t["size"][1] == 0.6
            and t["size"][0] < 0.6]
    res["wall tines"] = len(wall)
    # feet sit on the plate, 1 mm thick, only under fins that start there
    on_bed = sum(1 for f in fins if min(p[1] for p in f["poly"]) < 0.01)
    res["fins starting on the plate"] = on_bed
    res["fins standing on the part"] = len(fins) - on_bed
    if fins:
        hs = [max(p[1] for p in f["poly"]) - min(p[1] for p in f["poly"]) for f in fins]
        res["fin height max (mm)"] = round(max(hs), 2)
    print(json.dumps(res, indent=1))
    bad = res["fins closer than 0.2 mm"] + res["feet closer than 0.2 mm"] + loose_part + loose_fin \
        + res["fins without any tine"]
    print("FAILED" if bad else "OK")
    return 1 if bad else 0


TINE_H_MIN = 0.25   # wall tines are one layer tall; top and bottom tines span the gap + overlaps

if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2], "--plant" in sys.argv))
