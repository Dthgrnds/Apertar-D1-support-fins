# /// script
# dependencies = ["trimesh", "numpy", "embreex", "rtree", "scipy"]
# ///
"""Check the Body's printed threads on its mesh.

For each hole in supports/body_threads.json, rays from the axis outward, over the
thread's length and all round, find the bore surface. A thread is there if:
  * every ray hits between the minor and the major diameter (no hole wider than the
    thread, no plug narrower; the facets may sit their sag inside the minor),
  * about half the rays hit a tooth (a flank or crest) and half the root,
  * the surface along a line parallel to the axis repeats once per pitch (on threads
    at least 2.5 pitches long).
It also reports the thinnest wall outside the thread's major diameter.

usage: uv run tools/check_threads.py BODY.stl [supports/body_threads.json]
"""
import json
import math
import sys

import numpy as np
import trimesh


def main(stl, spec="supports/body_threads.json"):
    m = trimesh.load(stl)
    ray = trimesh.ray.ray_pyembree.RayMeshIntersector(m)
    holes = json.load(open(spec))["holes"]
    failed = 0
    for h in holes:
        k = "XYZ".index(h["axis"])
        R = h["major"] / 2
        P = h["pitch"]
        r_min = R - 5 / 8 * 0.8660254 * P
        zs = np.arange(0.6 + P / 2, h["depth"] - P / 4, P / 16)   # along the axis, from the mouth
        angs = np.linspace(0, 2 * math.pi, 24, endpoint=False)
        o, d = [], []
        for z in zs:
            for a in angs:
                c = [h["centre"][0], h["centre"][1]]
                c.insert(k, h["face"] - h["out"] * z)
                v = [math.cos(a), math.sin(a)]
                v.insert(k, 0.0)
                o.append(c)
                d.append(v)
        o, d = np.array(o), np.array(d)
        loc, ir, _ = ray.intersects_location(o, d, multiple_hits=False)
        r = np.full(len(o), np.inf)
        for p, i in zip(loc, ir):
            r[i] = min(r[i], np.linalg.norm(p - o[i]))
        r = r.reshape(len(zs), len(angs))
        sag = r_min * (1 - math.cos(math.pi / 16))     # the thread is faceted, 16 a turn
        lo_ok = np.isfinite(r).all() and r.min() > r_min - sag - 0.03
        hi_ok = np.isfinite(r).all() and r.max() < R + 0.05
        tooth = float((r < (r_min + R) / 2).mean()) if np.isfinite(r).all() else 0.0
        # period of the surface along the axis: the autocorrelation's first peak
        prof = r - r.mean(axis=0)
        ac = np.array([np.mean(prof[:len(zs) - s] * prof[s:]) for s in range(1, len(zs) // 2)])
        lag = (int(np.argmax(ac[4:])) + 5) * P / 16 if len(ac) > 6 else 0.0
        period_ok = abs(lag - P) < P / 8 or zs[-1] - zs[0] < 2.5 * P   # too short to tell
        # wall outside the major diameter
        o2 = o + d * (R + 0.05)
        loc2, ir2, _ = ray.intersects_location(o2, d, multiple_hits=False)
        w = np.full(len(o2), np.inf)
        for p, i in zip(loc2, ir2):
            w[i] = min(w[i], np.linalg.norm(p - o2[i]))
        wall = float(w.min()) + 0.05
        ok = lo_ok and hi_ok and 0.3 < tooth < 0.7 and period_ok
        failed += not ok
        print(f"{h['axis']}{'+' if h['out'] > 0 else '-'} {str(h['centre']):14s} {h['size']:8s} "
              f"depth {h['depth']:5.2f}  bore r {np.nanmin(r):.2f}..{np.nanmax(r):.2f} "
              f"(minor {r_min:.2f}, major {R:.2f})  teeth {tooth:.2f}  period {lag:.2f}/{P:.2f}  "
              f"wall {wall:.2f}  {'ok' if ok else 'FAILED'}")
    print("OK" if not failed else f"FAILED: {failed} holes")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
