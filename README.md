# Apertar D1 – support fins

The [Apertar D1](https://github.com/Apertar-Studio/Apertar-D1) camera parts by
Apertar Studio, remade with print-ready break-away supports built in, and printed threads in place
of the Body's heat-insert holes. The ready-to-print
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

Under each overhang that needs support stands a **box of single-line walls**: a wall
along the outline of the area, except where the model's own wall stands beside it
(that edge of the ceiling is already held, and a support wall there would only stick
to the model), a few inner walls only where the ceiling would otherwise bridge more
than 10 mm, and, under boxes taller than 15 mm, a cross
wall every 25 mm to brace them. Every wall is one 0.45 mm line, so a slicer prints it
as a single extrusion.

| Feature | Value |
| --- | --- |
| Wall | 0.45 mm thick (one line of a 0.4 mm nozzle), vertical |
| Box | walls along the area's outline, but none beside a wall of the model; inner walls at most 10 mm apart, cross walls every 25 mm under boxes taller than 15 mm |
| Gap to the part | two layers (0.32 mm) above and below, 0.2 mm sideways |
| Contact tines | span the 0.32 mm gap, 0.4 mm wide, about one per cm along the wall's top (at least one a wall); also under walls that stand on the part |
| Wall tines | where a wall end meets a part wall: 0.16 mm tall (one layer), 0.4 mm wide, 3 near its base (every 3rd layer), then about one per cm of height, on whole layers |
| Wall top | rounded corners (up to 1 mm radius); contact tines sit on the flat crest |
| Flared foot | elliptical, 0.52 mm thick (three layers: 0.2 + 0.16 + 0.16), 2.8 mm wide, 1.5 mm past each plate contact, only under walls that start on the build plate, and kept 0.2 mm from the part |
| Walls standing on the part | no foot, only the wall and its tines |
| Holes | horizontal round holes up to 7 mm across print unsupported; 7–10 mm holes get one thin wall along their axis, with tines; larger openings get a box. Threaded holes get no support |
| Key plates (Body) | in each round opening through the Body's rear wall, the support carries a 2.7 mm plate across the opening just inside its mouth, with a vertical slot (1.2 mm wide, 1.5 mm deep) in its outer face: put a small flat screwdriver in the slot and twist to break the support loose. The shallow step at the mouth of these openings is left unsupported, so the slot stays reachable |

**Print at 0.16 mm layers with a 0.2 mm first layer** (the usual 0.16 mm profile in
Bambu Studio, OrcaSlicer and PrusaSlicer). The gaps are two 0.16 mm layers, and the
wall tines sit on whole layers of that grid.

## Threads in the Body

The Body's 20 heat-insert holes are replaced by **printed UNC threads**, so 3/8"
to 1/4" thread adapters (or 1/4" screws) go straight in:

| Holes | Thread | Depth |
| --- | --- | --- |
| bottom (4) | 3/8"-16 | 10 mm |
| sides, front, middle two of each side (4) | 3/8"-16 | 11.8 mm |
| sides, rear (2 a side) | 3/8"-16 | left 10 and 9 mm; right 5.5 and 4 mm, where the hole opens into the Body's inside |
| top, front V, inner two (2) | 3/8"-16 | 12 mm |
| sides, front, top and bottom corner holes (2 a side) | 1/4"-20 | 12 mm |
| top, front V, outer two (2) | 1/4"-20 | 12 mm |

The six 1/4"-20 holes sit too close to other features for 3/8": a 3/8" thread
would break into the top-front recess (outer top holes) or leave 0.5 mm of wall to
the front-plate screw holes (side corner holes).

The threads are **snug**: printed at basic size, with a 0.6 mm lead-in chamfer, to be
cleaned up with a 3/8"-16 or 1/4"-20 tap. They are modelled as flat facets, 16 a
turn, which sit up to 0.08 mm inside the true thread. Every hole keeps at least
1.1 mm of wall outside the thread. Threaded holes get no supports.

## Regenerating

Needs [uv](https://docs.astral.sh/uv/) and the text-to-cad `cad` CLI
(`uv tool install cad`, then `cad server start`).

```
git clone https://github.com/Apertar-Studio/Apertar-D1 repo
cad step export "repo/STEP/<Part Name>.step" "vendor/<Part Name>.xbf"   # vendor/ is already included
cad run tools/export_oriented.py                                        # -> tmp/oriented/*.stl
uv run tools/fins.py tmp/oriented/<part>_oriented.stl supports/<part>.json
    # the Body: add --threads supports/body_threads.json --key-slots
uv run tools/check_fins.py tmp/oriented/<part>_oriented.stl supports/<part>.json
uv run tools/check_threads.py tmp/oriented/body_oriented.stl             # the Body's threads
cad run src/exports.py "<Part Name>"                                    # -> output/
```

The numbers at the top of `tools/fins.py` set every dimension above.

| Path | What it is |
| --- | --- |
| `vendor/` | the upstream STEP files converted to xbf |
| `src/parts.py` | each part turned to print orientation |
| `src/threads.py` | the Body's printed threads, in place of its heat-insert holes |
| `tools/fins.py` | finds the overhangs and lays out fins, tines and feet → `supports/*.json` |
| `tools/check_fins.py` | an independent check of clearance and tine contact |
| `tools/check_threads.py` | a check of the Body's threads on its mesh: size, pitch and wall |
| `tools/export_oriented.py` | the oriented meshes the generator reads, and `supports/body_threads.json` |
| `src/supported.py`, `src/exports.py` | build the part plus supports and write `output/` |

Nothing has been sliced or test-printed yet.

## License

MIT, as upstream. The original models are © 2026 Apertar Studio: see [LICENSE](LICENSE).
