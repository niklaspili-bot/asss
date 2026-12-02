#!/usr/bin/env python3
"""Parametric oud bowl ribs -> STEP (solids) + DXF (flat cutting templates).

Geometry
--------
* Soundboard lies in the XY plane (z = 0); bowl hangs below it (z < 0).
* Body axis is X: neck joint at x = 0, tail at x = BODY_LENGTH.
* Bowl outer surface = half a solid of revolution about X with radius r(x)
  (so depth == half-width at every station, the classic oud bowl).
* The half-circle is split into N equal ribs of angle a = 180/N degrees.
  Each rib's two side faces are radial planes through the X axis, so every
  rib edge carries a bevel of a/2 relative to the rib's surface normal and
  neighbouring ribs mate face-to-face with no gap (true bevelled joint).

Usage:  python3 generate.py [--ribs 21 7] [--out out]
"""
import argparse
import math
from pathlib import Path

import cadquery as cq
import ezdxf
import numpy as np

# ---- default dimensions (mm) -----------------------------------------------
BODY_LENGTH = 490.0      # soundboard length, neck joint -> tail
MAX_HALF_WIDTH = 182.5   # half of 365 mm max width (= bowl depth)
WIDEST_AT = 0.60         # widest point as fraction of length from the neck
RIB_THICKNESS = 2.5      # finished rib thickness
N_PROFILE_PTS = 81       # points used for the meridian spline


def radius(x, L=BODY_LENGTH, R=MAX_HALF_WIDTH, widest=WIDEST_AT):
    """Half-width (== bowl radius) at station x. Pear shape, r(0)=r(L)=0."""
    t = np.clip(np.asarray(x, float) / L, 0.0, 1.0)
    p = math.log(0.5) / math.log(widest)          # puts the maximum at `widest`
    u = t ** p
    return R * np.sqrt(np.clip(1.0 - (2.0 * u - 1.0) ** 2, 0.0, None))


def stations(n=N_PROFILE_PTS, L=BODY_LENGTH):
    # cosine spacing: dense near the tips where the curve turns fast
    k = np.linspace(0.0, math.pi, n)
    return 0.5 * L * (1.0 - np.cos(k))


def _root(f, a, b, it=80):
    fa = f(a)
    for _ in range(it):
        m = 0.5 * (a + b)
        fm = f(m)
        if (fm > 0) == (fa > 0):
            a, fa = m, fm
        else:
            b = m
    return 0.5 * (a + b)


def meridian_face(L=BODY_LENGTH, t=RIB_THICKNESS):
    """Planar face in XY (y = radius) between the outer and inner skins."""
    xs = stations()
    outer = [cq.Vector(float(x), float(radius(x)), 0) for x in xs]
    outer[0] = cq.Vector(0, 0, 0)
    outer[-1] = cq.Vector(L, 0, 0)

    # inner skin y = r - t exists between the two points where r(x) == t
    xm = L * WIDEST_AT
    xa = _root(lambda x: float(radius(x)) - t, 0.0, xm)
    xb = _root(lambda x: float(radius(x)) - t, xm, L)
    xi = np.linspace(0.0, math.pi, N_PROFILE_PTS)
    xi = xa + (xb - xa) * 0.5 * (1.0 - np.cos(xi))
    inner = [cq.Vector(float(x), max(float(radius(x)) - t, 0.0), 0) for x in xi]
    inner[0] = cq.Vector(xa, 0, 0)
    inner[-1] = cq.Vector(xb, 0, 0)
    inner.reverse()

    e_out = cq.Edge.makeSpline(outer)
    e_tail = cq.Edge.makeLine(cq.Vector(L, 0, 0), cq.Vector(xb, 0, 0))
    e_in = cq.Edge.makeSpline(inner)
    e_neck = cq.Edge.makeLine(cq.Vector(xa, 0, 0), cq.Vector(0, 0, 0))
    wire = cq.Wire.assembleEdges([e_out, e_tail, e_in, e_neck])
    return cq.Face.makeFromWires(wire), (xa, xb)


def make_rib(n_ribs):
    """Rib 0 of n: revolved meridian face, sides on radial (bevelled) planes."""
    face, _ = meridian_face()
    a = 180.0 / n_ribs
    # revolve about X from +Y towards +Z, then flip so the bowl is below z=0
    solid = cq.Solid.revolve(face, a, cq.Vector(0, 0, 0), cq.Vector(1, 0, 0))
    solid = solid.rotate(cq.Vector(0, 0, 0), cq.Vector(1, 0, 0), -a)
    return solid.fix()   # occupies angles [-a, 0] measured from +Y about +X


def rib_placed(base, i, n_ribs):
    a = 180.0 / n_ribs
    return base.rotate(cq.Vector(0, 0, 0), cq.Vector(1, 0, 0), -a * i)


# ---- DXF -------------------------------------------------------------------
def template_points(n_ribs, skin="outer"):
    """Developed rib: arc length along the meridian vs half-width on the skin."""
    off = 0.0 if skin == "outer" else RIB_THICKNESS
    xs = np.linspace(0.0, BODY_LENGTH, 2001)
    r = np.clip(radius(xs) - off, 0.0, None)
    mask = r > 0
    xs, r = xs[mask], r[mask]
    seg = np.hypot(np.diff(xs), np.diff(r))
    s = np.concatenate([[0.0], np.cumsum(seg)])
    half = r * math.radians(180.0 / n_ribs) / 2.0   # half arc-width on skin
    return xs, s, half


def write_template_dxf(n_ribs, path):
    a = 180.0 / n_ribs
    doc = ezdxf.new("R2010", setup=True)
    doc.units = ezdxf.units.MM
    for name, col in [("OUTLINE", 7), ("INNER_SKIN", 5), ("CENTERLINE", 1),
                      ("STATIONS", 8), ("TEXT", 3)]:
        doc.layers.add(name, color=col)
    msp = doc.modelspace()

    xs, s, h = template_points(n_ribs, "outer")
    pts = [(si, hi) for si, hi in zip(s, h)] + \
          [(si, -hi) for si, hi in zip(s[::-1], h[::-1])]
    msp.add_lwpolyline(pts, close=True, dxfattribs={"layer": "OUTLINE"})

    # inner-skin outline (reference: narrower by the bevel), aligned at the
    # same x stations, offset in s so both share the station marks
    xi, si_, hi = template_points(n_ribs, "inner")
    s_at = np.interp(xi, xs, s)
    pts_i = [(p, q) for p, q in zip(s_at, hi)] + \
            [(p, -q) for p, q in zip(s_at[::-1], hi[::-1])]
    msp.add_lwpolyline(pts_i, close=True, dxfattribs={"layer": "INNER_SKIN"})

    msp.add_line((0, 0), (s[-1], 0), dxfattribs={"layer": "CENTERLINE"})

    # station ticks every 50 mm of body length, with local width
    for xst in range(50, int(BODY_LENGTH), 50):
        sv = float(np.interp(xst, xs, s))
        hv = float(np.interp(xst, xs, h))
        msp.add_line((sv, -hv - 4), (sv, hv + 4), dxfattribs={"layer": "STATIONS"})
        msp.add_text(f"x={xst} w={2*hv:.1f}", height=3,
                     dxfattribs={"layer": "TEXT", "rotation": 90}
                     ).set_placement((sv - 1.5, hv + 6))

    imax = int(np.argmax(h))
    notes = [
        f"OUD BOWL RIB TEMPLATE - {n_ribs} RIBS (cut {n_ribs})",
        f"developed length {s[-1]:.1f} mm, max width {2*h[imax]:.1f} mm (outer skin)",
        f"rib angle {a:.4f} deg, EDGE BEVEL {a/2:.4f} deg each side",
        f"thickness {RIB_THICKNESS} mm; white=outer skin, blue=inner skin",
        "neck end at left (s=0), tail at right; add trim allowance before cutting",
    ]
    y0 = -h[imax] - 20
    for k, line in enumerate(notes):
        msp.add_text(line, height=5, dxfattribs={"layer": "TEXT"}
                     ).set_placement((0, y0 - 9 * k))
    doc.saveas(path)
    return s[-1], 2 * h[imax]


def write_section_dxf(n_ribs, path, x_station=None):
    """Cross-section at the widest station: shows every rib and its bevels."""
    x_station = BODY_LENGTH * WIDEST_AT if x_station is None else x_station
    R = float(radius(x_station))
    Ri = R - RIB_THICKNESS
    a = math.pi / n_ribs
    doc = ezdxf.new("R2010", setup=True)
    doc.units = ezdxf.units.MM
    doc.layers.add("RIBS", color=7)
    doc.layers.add("SOUNDBOARD", color=1)
    doc.layers.add("TEXT", color=3)
    msp = doc.modelspace()
    for i in range(n_ribs):
        t0, t1 = -i * a, -(i + 1) * a     # 0 = +Y (bass side), -pi = -Y
        p = lambda rr, tt: (rr * math.cos(tt), rr * math.sin(tt))
        n = 24
        outer = [p(R, t0 + (t1 - t0) * k / n) for k in range(n + 1)]
        inner = [p(Ri, t1 + (t0 - t1) * k / n) for k in range(n + 1)]
        msp.add_lwpolyline(outer + inner, close=True, dxfattribs={"layer": "RIBS"})
    msp.add_line((-R - 10, 0), (R + 10, 0), dxfattribs={"layer": "SOUNDBOARD"})
    msp.add_text(f"{n_ribs}-rib section at x={x_station:.0f} mm, R={R:.1f}, "
                 f"bevel {math.degrees(a)/2:.3f} deg/edge",
                 height=5, dxfattribs={"layer": "TEXT"}).set_placement((-R, 12))
    doc.saveas(path)


# ---- main ------------------------------------------------------------------
def build(n_ribs, out_root):
    out = Path(out_root) / f"{n_ribs}_ribs"
    out.mkdir(parents=True, exist_ok=True)
    base = make_rib(n_ribs)
    assert base.isValid(), "rib solid invalid"

    cq.exporters.export(cq.Workplane().add(base), str(out / f"rib_{n_ribs}.step"))

    asm = cq.Assembly(name=f"oud_bowl_{n_ribs}_ribs")
    colours = [cq.Color(0.80, 0.62, 0.40), cq.Color(0.35, 0.18, 0.10)]
    for i in range(n_ribs):
        asm.add(rib_placed(base, i, n_ribs), name=f"rib_{i+1:02d}",
                color=colours[i % 2])
    asm.export(str(out / f"bowl_{n_ribs}_ribs_assembly.step"))

    length, width = write_template_dxf(n_ribs, out / f"rib_{n_ribs}_template.dxf")
    write_section_dxf(n_ribs, out / f"bowl_{n_ribs}_section.dxf")
    return base, length, width


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ribs", type=int, nargs="+", default=[21, 7])
    ap.add_argument("--out", default=str(Path(__file__).parent / "out"))
    args = ap.parse_args()
    for n in args.ribs:
        rib, L, W = build(n, args.out)
        print(f"{n:2d} ribs: bevel {90/n:.3f} deg/edge, volume {rib.Volume():.0f} mm3, "
              f"template {L:.1f} x {W:.1f} mm")
