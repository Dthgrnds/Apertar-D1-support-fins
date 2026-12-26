# /// script
# dependencies = ["cad[build123d]"]
# ///
"""Printed UNC threads in place of the Body's heat-insert holes.

The Body has 20 heat-insert holes (16 for 1/4" inserts, 4 for 3/8" inserts): four on
the bottom, four at the front of each side, two at the rear of each side and four in a
V on the top front. Each is recut as a printed internal thread with a 45 degree
lead-in at its mouth: 3/8"-16, for 3/8" to 1/4" thread adapters, where the wall
allows it, and 1/4"-20 at the six holes too close to other features for 3/8" (the
outer two of the top V, which a 3/8" thread would break into the top-front recess,
and the side-front corner holes, 0.5 mm from the front-plate screw holes).

The threads are printed snug, at basic size, to be cleaned up with a tap. Each runs
as deep as the hole has wall all round it: some side-rear holes open into the
Body's inside before their old bottom (WALL_DEPTH, measured on the mesh).
"""
import math
from collections import defaultdict

import build123d as bd

INCH = 25.4
ALLOWANCE = 0.0                   # snug: basic size, cleaned up with a tap
UNC_3_8 = (3 / 8 * INCH + ALLOWANCE, INCH / 16)    # (major diameter, pitch)
UNC_1_4 = (1 / 4 * INCH + ALLOWANCE, INCH / 20)
LEAD_IN = 0.6                     # 45 degree chamfer at the mouth
# holes (axis, sign out of the part, centre rounded to 1 mm) that take 1/4"-20
QUARTER = {(2, 1, (-35, 58)), (2, 1, (35, 58)),
           (0, -1, (53, 9)), (0, -1, (53, 99)), (0, 1, (53, 9)), (0, 1, (53, 99))}
# depth with wall all round a 3/8" thread, where it is less than the old hole's
WALL_DEPTH = {(0, -1, (-44, 18)): 10.0, (0, -1, (-44, 90)): 9.0,
              (0, 1, (-47, 18)): 5.5, (0, 1, (-47, 90)): 4.0}
# heat-insert hole diameters in the vendor model: 1/4" (ribbed 6.75 / 8.09) and
# 3/8" (ribbed 9.97 / 11.69)
INSERT_DIAMETERS = (6.75, 8.09, 9.97, 11.69)
N_HOLES = 20


def thread_teeth(length, major, pitch, n=16):
    """the teeth of an internal UNC thread around +Z, spanning z = 0..length, as a
    faceted solid (n flat segments a turn, under 0.1 mm from the true helix; OCC
    fuses helical B-spline threads unreliably). The flat crest sits on the minor
    diameter, the root band 0.3 mm inside the wall."""
    h = 0.8660254 * pitch
    r_min = major / 2 - 5 / 8 * h          # internal minor diameter / 2
    root = major / 2 + 0.3
    c = pitch / 8                           # crest flat
    w = c + 2 * (root - r_min) * math.tan(math.radians(30))
    run = length - w
    m = max(2, int(round(run / pitch * n)))
    prof = [(r_min, -c / 2), (root, -w / 2), (root, w / 2), (r_min, c / 2)]
    secs = []
    for i in range(m + 1):
        th = 2 * math.pi * (run / pitch) * i / m
        dz = run * i / m + w / 2
        ct, st = math.cos(th), math.sin(th)
        secs.append([bd.Vector(r * ct, r * st, z + dz) for r, z in prof])
    faces = []
    for i in range(m):
        A, B = secs[i], secs[i + 1]
        for k in range(4):
            k2 = (k + 1) % 4
            faces.append(bd.Face(bd.Wire.make_polygon([A[k], B[k], B[k2]], close=True)))
            faces.append(bd.Face(bd.Wire.make_polygon([A[k], B[k2], A[k2]], close=True)))
    faces.append(bd.Face(bd.Wire.make_polygon(secs[0], close=True)))
    faces.append(bd.Face(bd.Wire.make_polygon(secs[-1][::-1], close=True)))
    return bd.Solid(bd.Shell(faces))


def _cyl(face):
    from OCP.BRepAdaptor import BRepAdaptor_Surface
    s = BRepAdaptor_Surface(face.wrapped)
    c = s.Cylinder() if face.geom_type == bd.GeomType.CYLINDER else s.Cone()
    a = c.Axis()
    d, o = a.Direction(), a.Location()
    return (d.X(), d.Y(), d.Z()), (o.X(), o.Y(), o.Z()), c


def insert_holes(shape):
    """the heat-insert holes: dict(axis index, sign out of the part, centre (2 coords),
    inner end, outer face, fill radius)."""
    bb = shape.bounding_box()
    lo = (bb.min.X, bb.min.Y, bb.min.Z)
    hi = (bb.max.X, bb.max.Y, bb.max.Z)
    groups = defaultdict(list)
    for f in shape.faces():
        if f.geom_type != bd.GeomType.CYLINDER:
            continue
        d, o, c = _cyl(f)
        k = max(range(3), key=lambda i: abs(d[i]))
        if abs(d[k]) < 0.999:
            continue
        if not any(abs(2 * c.Radius() - D) < 0.02 for D in INSERT_DIAMETERS):
            continue
        cen = tuple(round(o[i], 1) for i in range(3) if i != k)
        # holes on opposite sides can share an axis line
        side = 1 if (f.center().X, f.center().Y, f.center().Z)[k] > (lo[k] + hi[k]) / 2 else -1
        groups[(k, cen, side)].append(f)
    holes = []
    for (k, cen, _), fs in groups.items():
        b = [f.bounding_box() for f in fs]
        a0 = min((x.min.X, x.min.Y, x.min.Z)[k] for x in b)
        a1 = max((x.max.X, x.max.Y, x.max.Z)[k] for x in b)
        # the open end is the one at the part's outside
        out = 1 if hi[k] - a1 < a0 - lo[k] else -1
        face = hi[k] if out > 0 else lo[k]
        inner = a0 if out > 0 else a1
        r = max(_cyl(f)[2].Radius() for f in fs)
        holes.append(dict(k=k, out=out, cen=cen, inner=inner, face=face, r_fill=r + 0.05))
    holes.sort(key=lambda h: (h["k"], h["out"], h["cen"]))
    return holes


def _frame(h, at):
    """a location on the hole's axis at axis coordinate `at`, with +Z pointing into
    the part."""
    k = h["k"]
    p = list(h["cen"])
    p.insert(k, at)
    z = [0.0, 0.0, 0.0]
    z[k] = -float(h["out"])
    x = [1.0, 0.0, 0.0] if k != 0 else [0.0, 1.0, 0.0]
    return bd.Location(bd.Plane(origin=tuple(p), x_dir=tuple(x), z_dir=tuple(z)))


def _key(h):
    return (h["k"], h["out"], tuple(int(round(c)) for c in h["cen"]))


def hole_specs(shape):
    """the insert holes, each with the thread it gets: size, major diameter, pitch and
    depth."""
    holes = insert_holes(shape)
    assert len(holes) == N_HOLES, f"found {len(holes)} insert holes, expected {N_HOLES}"
    keys = {_key(h) for h in holes}
    assert QUARTER <= keys and set(WALL_DEPTH) <= keys, "the hole table does not match the model"
    for h in holes:
        key = _key(h)
        major, pitch = UNC_1_4 if key in QUARTER else UNC_3_8
        h.update(size='1/4"-20' if key in QUARTER else '3/8"-16', major=major, pitch=pitch,
                 depth=min(abs(h["face"] - h["inner"]), WALL_DEPTH.get(key, math.inf)))
    return holes


def thread_holes(shape, verbose=False):
    """the shape with every insert hole recut as a printed thread; also the holes,
    each with its thread's size and depth."""
    holes = hole_specs(shape)
    A = bd.Align.CENTER, bd.Align.CENTER, bd.Align.MIN
    # first bore out every old hole and its ribs (where the old hole is wider than
    # the new bore, a sleeve brings it back down), while the body is still the vendor's
    # clean solid
    out = shape
    for h in holes:
        R, depth = h["major"] / 2, h["depth"]
        mouth = _frame(h, h["face"])
        rc = max(h["r_fill"] + 0.1, R)
        v0 = out.volume
        # the bore runs to the old hole's bottom (stopping it short, inside the old
        # ribs, upsets OCC); the thread and any sleeve only as deep as the wall
        # (0.1 mm past it: a cutter ending flush with the old bottom can miss entirely)
        bore = abs(h["face"] - h["inner"]) + 0.1
        out = out.cut(mouth * bd.Pos(0, 0, -1) * bd.Cylinder(rc, bore + 1, align=A))
        assert v0 - out.volume > 20, f"the bore at {h['cen']} cut nothing"
        if rc > R + 0.01:
            out = out.fuse(mouth * (bd.Cylinder(rc + 0.1, depth, align=A) -
                                    bd.Pos(0, 0, -1) * bd.Cylinder(R, depth + 2, align=A)))
        out = out.cut(mouth * bd.Pos(0, 0, -0.01) *
                      bd.Cone(R + LEAD_IN + 0.01, R, LEAD_IN + 0.01, align=A))
        ss = out.solids()
        assert out.is_valid and len(ss) == 1 and (rc > R + 0.01 or out.volume < v0 + 1), \
            f"boring the hole at {h['cen']} broke the body"
        out = ss[0]
    # then all the teeth in one fuse (fused one after another, OCC loses some of them
    # as the body's tolerances grow), and a repair pass over the result
    teeth = []
    for h in holes:
        mouth = _frame(h, h["face"])
        teeth.append(mouth * (bd.Pos(0, 0, LEAD_IN) *
                              thread_teeth(h["depth"] - LEAD_IN, h["major"], h["pitch"])))
    v0 = out.volume
    out = out.fuse(*teeth).fix()
    ss = out.solids()
    gain = (out.volume - v0) / sum(t.volume for t in teeth)
    if verbose:
        print(f"teeth joined: {gain:.2f} of their volume is new material")
    # the rest of each tooth's volume is its root band, inside the wall
    assert out.is_valid and len(ss) == 1 and 0.5 < gain < 0.75, "the threads did not join the body"
    out = ss[0]
    return out, holes
