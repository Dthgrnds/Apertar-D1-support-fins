# /// script
# dependencies = ["cad[build123d]"]
# ///
"""Apertar D1 parts in print orientation with break-away support fins.

The supports come from tools/fins.py (supports/<part>.json): boxes of single-line
walls under the overhang that stop two layers (0.32 mm) below and 0.2 mm beside the
part, contact tines across that gap, rounded top corners, and an elliptical
three-layer foot under walls that start on the plate. Supports in the round
openings of the Body's rear wall carry a key plate with a screwdriver slot.
"""
import json
import math
from pathlib import Path

import build123d as bd
from cad import model
from cad.build123d import memo

from parts import oriented_part

HERE = Path(__file__).resolve().parent
SUPPORTS = HERE / "../supports"
FIN_COLOR = "#3ccf4e"


def _wire(pts):
    return bd.Wire.make_polygon([bd.Vector(p[0], p[1], 0) for p in pts], close=True)


def _plane(o, u):
    return bd.Plane(origin=(o[0], o[1], 0), x_dir=(u[0], u[1], 0), z_dir=(u[1], -u[0], 0))


@memo
def support_solids(json_name: str) -> bd.Compound:
    data = json.loads((SUPPORTS / json_name).read_text())
    solids = []
    for f in data["fins"]:
        face = bd.Polygon(*[tuple(p) for p in f["poly"]], align=None)
        fin = bd.extrude(_plane(f["o"], f["u"]) * face, amount=f["t"] / 2, both=True)
        if "slot" in f:
            # a key plate: a vertical screwdriver slot in its outer face
            sl = f["slot"]
            z0 = min(p[1] for p in f["poly"]) - 1
            z1 = max(p[1] for p in f["poly"]) + 1
            n = sl["side"] * (f["t"] / 2 - sl["d"] / 2 + 0.05)
            cutter = _plane(f["o"], f["u"]) * bd.Pos(sl["s"], (z0 + z1) / 2, n) * \
                bd.Box(sl["w"], z1 - z0, sl["d"] + 0.1)
            fin = fin - cutter
        solids.append(fin)
    for t in data["tines"]:
        ang = math.degrees(math.atan2(t["u"][1], t["u"][0]))
        solids.append(bd.Pos(*t["c"]) * bd.Rot(0, 0, ang) * bd.Box(*t["size"]))
    for b in data["bases"]:
        face = bd.Face(_wire(b["outer"]), [_wire(h) for h in b["holes"]])
        solids.append(bd.extrude(face, amount=b["h"], dir=(0, 0, 1)))
    supports = bd.Compound(children=solids)
    return supports


def supported(name: str, json_name: str) -> bd.Compound:
    part = oriented_part(name)
    sup = support_solids(json_name)
    sup.label = "supports"
    sup.color = FIN_COLOR
    return bd.Compound(children=[part, sup], label=f"{name} with supports")


@model
def body_supported():
    return supported("Body", "body.json")


@model
def display_holder_supported():
    return supported("Display Holder", "display_holder.json")


@model
def front_plate_supported():
    return supported("Front Plate MFT Mount", "front_plate.json")


@model
def side_panel_left_supported():
    return supported("Side Panel - Left", "side_panel_left.json")


@model
def side_panel_right_supported():
    return supported("Side Panel - Right", "side_panel_right.json")


@model
def mft_support_supported():
    return supported("MFT Support", "mft_support.json")


@model
def release_lever_supported():
    return supported("V-Mount Release Lever", "release_lever.json")


SUPPORTED = {
    "Body": body_supported,
    "Display Holder": display_holder_supported,
    "Front Plate MFT Mount": front_plate_supported,
    "Side Panel - Left": side_panel_left_supported,
    "Side Panel - Right": side_panel_right_supported,
    "MFT Support": mft_support_supported,
    "V-Mount Release Lever": release_lever_supported,
}

if __name__ == "__main__":
    import sys
    only = sys.argv[1:]
    for name, fn in SUPPORTED.items():
        if not only or name in only:
            fn()
