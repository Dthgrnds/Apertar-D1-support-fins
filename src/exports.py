# /// script
# dependencies = ["cad[build123d]"]
# ///
"""Write the supported parts: STEP, STL and 3MF, in print orientation.

usage: cad run src/exports.py [part name ...]
"""
import sys
from pathlib import Path

from cad import model

from supported import SUPPORTED

OUT = Path(__file__).resolve().parent / "../output"

if __name__ == "__main__":
    only = sys.argv[1:]
    for d in ("STEP", "STL", "3MF"):
        (OUT / d).mkdir(parents=True, exist_ok=True)
    for name, fn in SUPPORTED.items():
        if only and name not in only:
            continue
        h = fn()
        stem = f"{name} - supported"
        model.export(h, OUT / "STEP" / f"{stem}.step")
        # 0.01 mm chords: a twentieth of the 0.2 mm fin clearance
        model.export(h, OUT / "STL" / f"{stem}.stl", OUT / "3MF" / f"{stem}.3mf",
                     tolerance=0.01, angle=5)
