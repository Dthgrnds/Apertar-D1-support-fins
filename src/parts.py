# /// script
# dependencies = ["cad[build123d]"]
# ///
"""Apertar D1 parts, turned to the print orientation shown in repo/Print Orientations.

Each part stands on its print face at z = 0, centred on the origin in X and Y. The
Body's heat-insert holes are recut as 3/8"-16 threads (src/threads.py).
"""
from pathlib import Path

import build123d as bd
from cad import model, xbf
from cad.build123d import leaves, memo

from threads import thread_holes

HERE = Path(__file__).resolve().parent
VENDOR = HERE / "../vendor"

# part name -> (rotation axis, degrees) that turns its print face to -Z.
ORIENT = {
    "Body": None,                          # -Z down
    "Display Holder": None,                # -Z down (flange on top)
    "Front Plate MFT Mount": ("X", 90),    # -Y down
    "Side Panel - Left": ("Y", -90),       # -X down
    "Side Panel - Right": ("Y", -90),      # -X down
    "MFT Support": ("X", 90),              # -Y down
    "V-Mount Release Lever": ("X", 90),    # -Y down
}
COLOR = "#d9772b"


@memo
def _threaded_body(shape: bd.Shape) -> bd.Shape:
    return thread_holes(shape)[0]


def oriented_part(name: str, threaded: bool = True) -> bd.Shape:
    """The part's solids, turned to print orientation and seated on z = 0 (the Body
    with its printed threads, unless threaded is False)."""
    tree = xbf.read(VENDOR / f"{name}.xbf")
    solids = [s for leaf in leaves(tree) for s in leaf.solids()]
    shape = bd.Compound(children=solids) if len(solids) > 1 else solids[0]
    rot = ORIENT[name]
    if rot is not None:
        axis = {"X": bd.Axis.X, "Y": bd.Axis.Y, "Z": bd.Axis.Z}[rot[0]]
        shape = shape.rotate(axis, rot[1])
    bb = shape.bounding_box()
    shape = shape.translate((-(bb.min.X + bb.max.X) / 2, -(bb.min.Y + bb.max.Y) / 2, -bb.min.Z))
    if name == "Body" and threaded:
        shape = _threaded_body(shape)
    shape.label = name
    shape.color = COLOR
    return shape


@model
def body_oriented():
    return oriented_part("Body")


@model
def display_holder_oriented():
    return oriented_part("Display Holder")


@model
def front_plate_oriented():
    return oriented_part("Front Plate MFT Mount")


@model
def side_panel_left_oriented():
    return oriented_part("Side Panel - Left")


@model
def side_panel_right_oriented():
    return oriented_part("Side Panel - Right")


@model
def mft_support_oriented():
    return oriented_part("MFT Support")


@model
def release_lever_oriented():
    return oriented_part("V-Mount Release Lever")


ORIENTED = {
    "Body": body_oriented,
    "Display Holder": display_holder_oriented,
    "Front Plate MFT Mount": front_plate_oriented,
    "Side Panel - Left": side_panel_left_oriented,
    "Side Panel - Right": side_panel_right_oriented,
    "MFT Support": mft_support_oriented,
    "V-Mount Release Lever": release_lever_oriented,
}

if __name__ == "__main__":
    for fn in ORIENTED.values():
        fn()
