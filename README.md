# Apertar D1 – support fins

The [Apertar D1](https://github.com/Apertar-Studio/Apertar-D1) camera parts by
Apertar Studio, remade with print-ready support fins built in. The ready-to-print
files are in [`output/`](output/).

Each file is one part **already in print orientation** (the orientations in
[upstream repo's](https://github.com/Apertar-Studio/Apertar-D1) `Print Orientations`), standing on z = 0, with its supports modelled in.
Load it as one object and **turn the slicer's own supports off**.

| Folder | Use |
| --- | --- |
| `output/3MF/` | slicer (Bambu Studio / OrcaSlicer). Load as one object with several parts. |
| `output/STL/` | any slicer: one mesh, the part and its supports overlap where the tines touch, and the slicer merges them. |
| `output/STEP/` | CAD: the part and each fin, tine and foot as separate solids. `Body - supported.step` (134 MB) is too big for git: download it from the Releases page. |

Parts with supports: Body, Display Holder, Front Plate MFT Mount, Side Panel Left and
Right, MFT Support and V-Mount Release Lever. Stack Top, Unmount Button, Unmount
Support, V-Mount Underplate and the two Meshes print flat without support: use the
originals in the upstream repo's `STL` folder.

## The supports

| Feature | Value |
| --- | --- |
| Fin wall | 0.8 mm thick (two lines of a 0.4 mm nozzle), vertical |
| Fin-to-part clearance | 0.2 mm everywhere |
| Contact tines | 0.2 mm tall (one layer at 0.2 mm), 0.6 mm wide, every ~2 mm along the fin's top; also under fins that stand on the part |
| Wall tines | where a fin end meets a part wall: 8 tines near the fin's base (every 2nd layer), then one every 5 layers |
| Fin top | rounded corners (up to 1 mm radius); contact tines sit on the flat crest |
| Flared foot | elliptical, 1 mm thick, 2.8 mm wide, 1.5 mm past each fin end, only under fins that start on the build plate, and kept 0.2 mm from the part |
| Fins standing on the part | no foot, only the wall and its tines |

**Print at 0.2 mm layers.** The tines are sized to one 0.2 mm layer. At the 0.16 mm
the repo recommends, they span about 1.25 layers. That still works, but they bond
a little more.

## Regenerating

Needs [uv](https://docs.astral.sh/uv/) and the text-to-cad `cad` CLI
(`uv tool install cad`, then `cad server start`).

```
git clone https://github.com/Apertar-Studio/Apertar-D1 repo
cad step export "repo/STEP/<Part Name>.step" "vendor/<Part Name>.xbf"   # vendor/ is already included
cad run tools/export_oriented.py                                        # -> tmp/oriented/*.stl
uv run tools/fins.py tmp/oriented/<part>_oriented.stl supports/<part>.json
uv run tools/check_fins.py tmp/oriented/<part>_oriented.stl supports/<part>.json
cad run src/exports.py "<Part Name>"                                    # -> output/
```

The numbers at the top of `tools/fins.py` set every dimension above.

| Path | What it is |
| --- | --- |
| `vendor/` | the upstream STEP files converted to xbf |
| `src/parts.py` | each part turned to print orientation |
| `tools/fins.py` | finds the overhangs and lays out fins, tines and feet → `supports/*.json` |
| `tools/check_fins.py` | an independent check of clearance and tine contact |
| `src/supported.py`, `src/exports.py` | build the part plus supports and write `output/` |

Nothing has been sliced or test-printed yet.

## License

MIT, as upstream. The original models are © 2026 Apertar Studio: see [LICENSE](LICENSE).
