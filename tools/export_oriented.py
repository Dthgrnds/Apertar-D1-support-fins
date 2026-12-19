# /// script
# dependencies = ["cad[build123d]"]
# ///
"""Export the oriented parts as the meshes tools/fins.py reads.

Usage: cad run tools/export_oriented.py [OUT_DIR]   (default tmp/oriented)
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
from parts import ORIENTED  # noqa: E402

KEY = {
    "Body": "body",
    "Display Holder": "display_holder",
    "Front Plate MFT Mount": "front_plate",
    "Side Panel - Left": "side_panel_left",
    "Side Panel - Right": "side_panel_right",
    "MFT Support": "mft_support",
    "V-Mount Release Lever": "release_lever",
}

if __name__ == "__main__":
    out = Path(sys.argv[1] if len(sys.argv) > 1 else "tmp/oriented")
    out.mkdir(parents=True, exist_ok=True)
    for name, fn in ORIENTED.items():
        fn().export(str(out / f"{KEY[name]}_oriented.stl"), tolerance=0.01, angle=5)
