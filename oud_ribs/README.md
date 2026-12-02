# Oud bowl ribs (21 and 7)

`generate.py` builds an oud bowl and splits it into N ribs that are all the same shape. It writes STEP solids and DXF cutting templates.

```
pip install -r requirements.txt
python3 generate.py            # builds 21 and 7 ribs into out/
python3 generate.py --ribs 15  # any other count
```

Default dimensions (mm): body length 490, max width 365 (bowl depth 182.5), widest point at 60 % of the length from the neck, ribs 2.5 thick. Change them in the constants at the top of `generate.py`.

| ribs | rib angle | edge bevel | max width (outer) | developed length |
|-----:|----------:|-----------:|------------------:|-----------------:|
| 21 | 8.571° | 4.286° | 27.3 | 652.4 |
| 7 | 25.714° | 12.857° | 81.9 | 652.4 |

## Bevelled joints
Each rib's side faces lie on planes that pass through the bowl's long axis. Each edge is therefore bevelled by half the rib angle (90°/N), so neighbouring ribs fit face to face. Checks on the generated STEP files found zero overlap between neighbouring ribs. Fusing all ribs gives one valid solid whose volume equals the sum of the rib volumes.

## Outputs (`out/<N>_ribs/`)
- `rib_N.step`: one rib solid. Every rib is identical, so cut N of these.
- `bowl_N_ribs_assembly.step`: all N ribs in place, with alternating colours. The soundboard is the plane z = 0, the neck is at x = 0 and the tail at x = 490.
- `rib_N_template.dxf`: flattened rib (length measured along the curve × width across it). Layers: OUTLINE (outer face), INNER_SKIN (inner face), CENTERLINE, STATIONS (width every 50 mm of body length), TEXT (bevel angle and notes). This is a 1:1 template. Add trim allowance before cutting.
- `bowl_N_section.dxf`: cross-section at the widest station, showing every rib and its bevels.

The bowl is modelled as a true half-solid of revolution, so the cross-section is a semicircle at every station. The rib tips meet on the axis at the neck and the tail, where a neck block and tail block would normally cover them.
