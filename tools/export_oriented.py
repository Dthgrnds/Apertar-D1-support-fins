# /// script
# dependencies = ["cad[build123d]"]
# ///
"""Export the oriented parts as the meshes tools/fins.py reads, and the Body's
threaded holes (supports/body_threads.json), which get no supports.

Usage: cad run tools/export_oriented.py [OUT_DIR]   (default tmp/oriented)
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
from parts import ORIENTED, oriented_part  # noqa: E402
from threads import hole_specs  # noqa: E402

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
    holes = [dict(axis="XYZ"[h["k"]], out=h["out"], centre=list(h["cen"]), face=h["face"],
                  depth=round(h["depth"], 3), size=h["size"], major=round(h["major"], 4),
                  pitch=round(h["pitch"], 4)) for h in hole_specs(oriented_part("Body", threaded=False))]
    path = Path(__file__).resolve().parent.parent / "supports" / "body_threads.json"
    path.write_text(json.dumps(dict(holes=holes), indent=1))
