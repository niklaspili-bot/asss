# Oud bowl ribs (21 and 7)

> **Do not cut ribs from `ribs_N_templates.dxf`.** Those templates are drawn symmetrically about a straight centreline. The true flat shape curves sideways by up to 50 mm, and some ribs are up to 13 mm shorter. Use the flat blanks from [`../rib_unfolding`](../rib_unfolding/README.md) instead.

`generate.py` builds an oud bowl and splits it into N ribs. It writes STEP solids and DXF cutting templates.

```
pip install -r requirements.txt
python3 generate.py            # builds 21 and 7 ribs into out/ (~30 s)
python3 generate.py --ribs 15  # any other count
```

## Dimensions (mm; constants at the top of `generate.py`)
- Body length 500, max width 400, max depth 130, ribs 2.5 thick.
- The widest point is at 60 % of the length from the neck (x = 300).
- The cross-section is a half-ellipse at every station, 400 wide × 130 deep at the widest point.
- The ribs are trimmed square at x = 20 (neck block face) and x = 492 (tail block).

## Rib layout and bevelled joints
At every station the outer half-ellipse is divided into N arcs of equal length, so all ribs have the same width there: 25.0 mm (21 ribs) or 74.9 mm (7 ribs) at the widest point. Each joint face follows the bowl's surface normal from the outer skin to the inner skin, so neighbouring ribs share exactly one face.

The section is an ellipse rather than a circle, so the ribs are not all identical. Rib k and rib N+1−k are mirror images. The bevel is steepest near the soundboard, where the ellipse curves tightly, and shallowest at the bottom.

Bevel at the widest station (degrees from square, bass-side edge / treble-side edge):

| 21 ribs | length | bevel | | 7 ribs | length | bevel |
|---|---:|---:|---|---|---:|---:|
| 1 & 21 | 588.3 | 8.36 / 8.16 | | 1 & 7 | 584.5 | 23.20 / 19.70 |
| 2 & 20 | 584.5 | 7.47 / 7.04 | | 2 & 6 | 560.6 | 13.12 / 10.93 |
| 3 & 19 | 577.8 | 6.14 / 5.71 | | 3 & 5 | 537.5 | 8.35 / 7.66 |
| 4 & 18 | 569.5 | 4.94 / 4.61 | | 4 | 528.4 | 7.04 / 7.04 |
| 5 & 17 | 560.6 | 4.04 / 3.80 | | | | |
| 6 & 16 | 551.9 | 3.41 / 3.24 | | | | |
| 7 & 15 | 544.1 | 2.97 / 2.86 | | | | |
| 8 & 14 | 537.5 | 2.67 / 2.60 | | | | |
| 9 & 13 | 532.5 | 2.48 / 2.43 | | | | |
| 10 & 12 | 529.4 | 2.37 / 2.35 | | | | |
| 11 | 528.4 | 2.33 / 2.33 | | | | |

For rib 1 (and its mirror), the first value is the edge that meets the soundboard. The template DXF also gives each rib's bevels at x = 100 and x = 400.

## Checks run on the exported STEP files
- Every rib is a valid solid.
- Neighbouring ribs touch without overlapping (0 mm³ overlap).
- Fusing all ribs gives one valid solid.
- The total volume matches an independent calculation (0.000 % difference).
- The bowl measures 400.0 wide × 130.0 deep.

## Outputs (`out/<N>_ribs/`)
- `rib_KK_of_N.step`: each rib as its own solid, already in its position in the bowl.
- `bowl_N_ribs_assembly.step`: all ribs, with alternating colours. The soundboard is the plane z = 0, the neck is towards x = 0 and the tail towards x = 500.
- `ribs_N_templates.dxf`: one flat template for each distinct rib (mirror pairs share one; flip it for the other side). Each template's length is measured along the rib's centreline, its width across the outer skin. It includes width marks every 50 mm and the bevel notes. The outlines are net size, so add allowance before cutting.
- `bowl_N_section.dxf`: cross-section at the widest point, showing every rib and joint.
