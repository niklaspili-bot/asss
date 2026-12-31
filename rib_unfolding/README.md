# Solid rib unfolding

`rib_unfold.py` turns a bowl into bent rib solids and their exact flat blanks, also as solids, with the bevel that changes along each edge. It works for any bowl whose cross-section keeps one shape and is only scaled along the body (oud, laouto, lute).

```
pip install -r requirements.txt
python3 rib_unfold.py laouto --filet 0.6   # 23 ribs, 495 x 380 x 200
python3 rib_unfold.py oud --ribs 21        # 500 x 400 x 130, outline of ../oud_ribs
python3 rib_unfold.py oud --ribs 7
```

Each run writes to `out/<bowl>_<N>/`:

- `ribs_bent.step`: the ribs in place in the bowl.
- `ribs_flat.step`: the flat blanks, nested with 10 mm gaps.
- `flat_rib_KK_of_N.step`: one flat blank per file.
- `ribs_flat.dxf`: `OUTER_BOTTOM` and `INNER_TOP` outlines, and `STATIONS` lines at fixed x for lining the rib up with the mould.

To add an instrument, write a function like `laouto()` that returns a `Bowl`, and list it in `PRESETS`.

## Method

1. **Flat facets.** The section is a polygon with N equal sides (optionally two wider side ribs). The section is only scaled along the body, so the direction across each rib never changes. Each rib is therefore a general cylinder and unfolds exactly, with no stretching.
2. **Sideways curve.** The foot of the perpendicular from the axis to a facet is usually not in the middle of the rib. The flat blank therefore curves sideways. Only the centre rib, and any rib that faces the axis squarely, comes out straight.
3. **Two skins.** The inner skin is the outer skin moved inwards along the true surface normal, so the thickness is constant. The joint edge at each depth is where the two neighbouring skins at that same depth meet. Both neighbours get the same joint face, and its bevel changes along the rib.
4. **Neutral axis.** Bending stretches the outer skin and shortens the inner one. The flat length is measured at mid thickness. The outer and inner outlines are placed on the same normal lines, which keeps them aligned.
5. **Filets.** Half the filet thickness is taken off each joint edge. The soundboard edge is left alone.
6. **Cutting side.** The outer skin is the wider one, so it lies on the table (z = 0). All bevels can then be cut from above on a 3-axis machine. The blanks are not mirrored: bent with the inner skin inwards, they give the rib in `ribs_bent.step`.

## Checks on every run

The build stops if one of these fails:

| Check | Limit | Laouto 23 | Oud 21 | Oud 7 |
|---|---:|---:|---:|---:|
| Volume, bent against flat | 0.1 % | 0.002 % | 0.003 % | 0.002 % |
| Flat length of a shared seam, both neighbours | 0.05 mm | 0.0001 | 0.0001 | 0.0001 |
| Gap between neighbours against filet thickness | 0.02 mm | 0.015 | 0.0001 | 0.0001 |

## Lessons worth keeping

- `Shape.Volume()` can be several per cent off on long, thin spline solids. Use `volume()` here, which integrates to a tolerance.
- A CAD boolean between two ribs that share one exact face (no filet) can hang. The joint gap is measured on points instead.
- Give the outline's tangent analytically. At a blunt tail the outline is vertical and numerical slopes fail.
- All four long edges of a rib must share one spline parameter. Otherwise the lines across the rib are no longer straight and the solid is not the shape that was unfolded.
- Rib ends are square to each rib, not to x, so compare seams between equal x stations.

## Limits

- The outer skin is made of flat facets, not a smooth ellipse. The middle of a facet lies inside the ellipse by up to 0.9 mm (oud, 21 ribs) or 7 mm (oud, 7 ribs). For a smooth outside, start from thicker ribs and scrape after gluing.
- The outlines are net size. Add allowance before cutting.
- The laouto's ribs stop where the half width is 20 mm at the tail, where the tail block closes the gap. They run about 12 mm past the neck joint in the flat, for trimming.
- Real wood does not bend exactly about mid thickness. Cut and bend three neighbouring ribs in cheap wood first.
