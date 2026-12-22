# Apertar D1 – support fins

The [Apertar D1](https://github.com/Apertar-Studio/Apertar-D1) camera parts by
Apertar Studio, remade with print-ready break-away supports built in. The ready-to-print
files are in [`output/`](output/).

Each file is one part **already in print orientation** (the orientations in
[upstream repo's](https://github.com/Apertar-Studio/Apertar-D1) `Print Orientations`), standing on z = 0, with its supports modelled in.
Load it as one object and **turn the slicer's own supports off**.

| Folder | Use |
| --- | --- |
| `output/3MF/` | slicer (Bambu Studio / OrcaSlicer). Load as one object with several parts. |
| `output/STL/` | any slicer: one mesh, the part and its supports overlap where the tines touch, and the slicer merges them. |
| `output/STEP/` | CAD: the part and each wall, tine and foot as separate solids. |

Parts with supports: Body, Display Holder, Front Plate MFT Mount, Side Panel Left and
Right, MFT Support and V-Mount Release Lever. Stack Top, Unmount Button, Unmount
Support, V-Mount Underplate and the two Meshes print flat without support: use the
originals in the upstream repo's `STL` folder.

## The supports

Under each overhang that needs support stands a hollow **shell**: thin walls along
the outline of the area, with inner walls only where the ceiling would otherwise
bridge more than 4.5 mm. Tall shells **branch like a tree**: a few posts, at the
corners and where walls cross, stand on the floor; within 12 mm of the ceiling
they branch out at 45°, along the walls and through the walls they cross, into a
continuous band under the ceiling. The lower part of a tall support is posts and
air.

| Feature | Value |
| --- | --- |
| Wall | 0.8 mm thick (two lines of a 0.4 mm nozzle), vertical; 0.45 mm (one line) inside holes |
| Shell | walls along the area's outline, inner walls at most 4.5 mm apart, cross walls every 12 mm under tall shells |
| Branching | in shells taller than 4 mm: posts 2.4 mm wide (cross-shaped where walls cross) stand on the floor and branch at 45° from at most 12 mm below the ceiling into an unbroken band, at least 1.5 mm deep, under it; posts are added until every point of the band is reached |
| Gap to the part | one layer (0.16 mm) above and below, 0.2 mm sideways |
| Contact tines | 0.16 mm tall (one layer), 0.6 mm wide, every ~2 mm along the wall's top; also under walls and posts that stand on the part |
| Wall tines | where a wall end meets a part wall: 8 tines near its base (every 2nd layer), then one every 5 layers, on whole layers |
| Wall top | rounded corners (up to 1 mm radius); contact tines sit on the flat crest |
| Flared foot | elliptical, 0.52 mm thick (three layers: 0.2 + 0.16 + 0.16), 2.8 mm wide, 1.5 mm past each plate contact, only under walls that start on the build plate, and kept 0.2 mm from the part |
| Walls standing on the part | no foot, only the wall and its tines |
| Holes | horizontal round holes up to 7 mm across print unsupported; 7–10 mm holes get one thin wall along their axis, with tines; larger openings get a shell. The Body's 7.4 mm threaded holes have no room for a wall 0.2 mm clear of the thread crests, so they print unsupported |

**Print at 0.16 mm layers with a 0.2 mm first layer** (the usual 0.16 mm profile in
Bambu Studio, OrcaSlicer and PrusaSlicer). The tines and gaps are one 0.16 mm layer,
and the wall tines sit on whole layers of that grid.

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
