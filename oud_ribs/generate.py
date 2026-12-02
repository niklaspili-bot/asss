#!/usr/bin/env python3
"""Parametric oud bowl ribs -> STEP (solids) + DXF (flat cutting templates).

Geometry
--------
* Soundboard lies in the XY plane (z = 0); bowl hangs below it (z < 0).
* Body axis is X: neck end at x = 0, tail at x = BODY_LENGTH.
* Soundboard outline half-width h(x): pear shape, widest at WIDEST_AT.
* Cross-section at every station is a half-ellipse: semi-axis h(x) across,
  h(x) * MAX_DEPTH / (MAX_WIDTH/2) deep.
* At every station the outer half-ellipse is divided into N arcs of EQUAL
  length, so all ribs have the same width at a given station.
* Joint faces follow the bowl's surface normal through each division point
  (outer skin -> inner skin). Neighbouring ribs therefore share one face
  exactly: a true bevelled joint. Because the section is elliptical, the
  bevel varies from rib to rib and along each rib; the DXF lists it.
* Ribs are trimmed square at NECK_TRIM / BODY_LENGTH - TAIL_TRIM where the
  neck block and tail block take over.

Usage:  python3 generate.py [--ribs 21 7] [--out out]
"""
import argparse
import math
from pathlib import Path

import cadquery as cq
import ezdxf
import numpy as np

# ---- dimensions (mm) ---------------------------------------------------------
BODY_LENGTH = 500.0      # soundboard length, neck end -> tail
MAX_WIDTH = 400.0        # soundboard max width
MAX_DEPTH = 130.0        # bowl max depth (below soundboard)
WIDEST_AT = 0.60         # widest point as fraction of length from the neck
RIB_THICKNESS = 2.5      # finished rib thickness
NECK_TRIM = 20.0         # ribs stop here (neck block face)
TAIL_TRIM = 8.0          # ribs stop this far from the tail tip (tail block)
N_STATIONS = 61          # loft sections along the body
N_ARC = 10               # samples across each rib in a section

HALF_W = MAX_WIDTH / 2.0
DEPTH_RATIO = MAX_DEPTH / HALF_W


def half_width(x):
    t = np.clip(np.asarray(x, float) / BODY_LENGTH, 0.0, 1.0)
    p = math.log(0.5) / math.log(WIDEST_AT)          # maximum at WIDEST_AT
    u = t ** p
    return HALF_W * np.sqrt(np.clip(1.0 - (2.0 * u - 1.0) ** 2, 0.0, None))


def stations(n=N_STATIONS):
    x0, x1 = NECK_TRIM, BODY_LENGTH - TAIL_TRIM
    k = np.linspace(0.0, math.pi, n)
    return x0 + (x1 - x0) * 0.5 * (1.0 - np.cos(k))   # denser near the ends


class Section:
    """Half-ellipse at station x, parametrised by arc length from +Y side."""

    def __init__(self, x, m=4000):
        self.x = float(x)
        self.a = float(half_width(x))          # across (y)
        self.b = self.a * DEPTH_RATIO          # depth (z)
        th = np.linspace(0.0, math.pi, m)
        y, z = self.a * np.cos(th), -self.b * np.sin(th)
        self.th = th
        self.s = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(y), np.diff(z)))])
        self.perimeter = self.s[-1]

    def theta(self, s):
        return np.interp(s, self.s, self.th)

    def outer(self, th):
        return np.stack([self.a * np.cos(th), -self.b * np.sin(th)], -1)

    def normal(self, th):
        y, z = self.a * np.cos(th), -self.b * np.sin(th)
        n = np.stack([y / self.a ** 2, z / self.b ** 2], -1)
        return n / np.linalg.norm(n, axis=-1, keepdims=True)

    def inner(self, th):
        return self.outer(th) - RIB_THICKNESS * self.normal(th)

    def joints(self, n_ribs):
        return self.theta(np.linspace(0.0, self.perimeter, n_ribs + 1))

    def rib_theta(self, n_ribs, i, k=N_ARC):
        s0, s1 = self.perimeter * i / n_ribs, self.perimeter * (i + 1) / n_ribs
        return self.theta(np.linspace(s0, s1, k + 1))


def _v(x, yz):
    return cq.Vector(x, float(yz[0]), float(yz[1]))


def rib_wire(sec, n_ribs, i):
    th = sec.rib_theta(n_ribs, i)
    o, n = sec.outer(th), sec.inner(th)
    e_out = cq.Edge.makeSpline([_v(sec.x, p) for p in o])
    e_j1 = cq.Edge.makeLine(_v(sec.x, o[-1]), _v(sec.x, n[-1]))
    e_in = cq.Edge.makeSpline([_v(sec.x, p) for p in n[::-1]])
    e_j0 = cq.Edge.makeLine(_v(sec.x, n[0]), _v(sec.x, o[0]))
    return cq.Wire.assembleEdges([e_out, e_j1, e_in, e_j0])


def make_ribs(n_ribs):
    secs = [Section(x) for x in stations()]
    ribs = []
    for i in range(n_ribs):
        wires = [rib_wire(s, n_ribs, i) for s in secs]
        solid = cq.Solid.makeLoft(wires, ruled=False)
        assert solid.isValid(), f"rib {i+1} invalid"
        ribs.append(solid)
    return ribs


# ---- bevels & flat templates -------------------------------------------------
def bevels(sec, n_ribs, i):
    """Bevel (deg) on the two edges of rib i at this station.

    Measured between the joint face and the square edge, i.e. the face
    perpendicular to the rib's chord across its width.
    """
    th = sec.joints(n_ribs)[[i, i + 1]]
    p = sec.outer(th)
    c = p[1] - p[0]
    c /= np.linalg.norm(c)
    out = []
    for nrm in sec.normal(th):
        # joint face direction (inward) vs chord-normal: angle from square
        out.append(abs(math.degrees(math.asin(np.clip(np.dot(-nrm, c), -1, 1)))))
    return out


def template(n_ribs, i, n=400):
    """Flattened rib: (s along rib centreline, half width) on outer skin."""
    xs = np.linspace(NECK_TRIM, BODY_LENGTH - TAIL_TRIM, n)
    pts, half = [], []
    for x in xs:
        sec = Section(x, m=1500)
        thc = sec.theta(sec.perimeter * (i + 0.5) / n_ribs)
        yz = sec.outer(np.array([thc]))[0]
        pts.append((x, *yz))
        half.append(sec.perimeter / n_ribs / 2.0)
    pts = np.array(pts)
    s = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))])
    return xs, s, np.array(half)


def unique_ribs(n_ribs):
    """Rib i and rib N-1-i are mirror images; return (index, label) pairs."""
    out = []
    for i in range((n_ribs + 1) // 2):
        j = n_ribs - 1 - i
        lab = f"rib {i+1}" if i == j else f"ribs {i+1} & {j+1} (mirror pair)"
        out.append((i, lab))
    return out


def write_templates_dxf(n_ribs, path):
    doc = ezdxf.new("R2010", setup=True)
    doc.units = ezdxf.units.MM
    for name, col in [("OUTLINE", 7), ("CENTERLINE", 1), ("STATIONS", 8), ("TEXT", 3)]:
        doc.layers.add(name, color=col)
    msp = doc.modelspace()
    x_wide = BODY_LENGTH * WIDEST_AT
    sec_w = Section(x_wide)
    max_half = sec_w.perimeter / n_ribs / 2.0
    pitch = 2 * max_half + 75
    y = 0.0
    summary = []
    for i, label in unique_ribs(n_ribs):
        xs, s, h = template(n_ribs, i)
        pts = [(a, y + b) for a, b in zip(s, h)] + [(a, y - b) for a, b in zip(s[::-1], h[::-1])]
        msp.add_lwpolyline(pts, close=True, dxfattribs={"layer": "OUTLINE"})
        msp.add_line((0, y), (s[-1], y), dxfattribs={"layer": "CENTERLINE"})
        for xst in range(50, int(BODY_LENGTH), 50):
            if not (xs[0] < xst < xs[-1]):
                continue
            sv, hv = float(np.interp(xst, xs, s)), float(np.interp(xst, xs, h))
            msp.add_line((sv, y - hv - 3), (sv, y + hv + 3), dxfattribs={"layer": "STATIONS"})
            msp.add_text(f"x{xst} w{2*hv:.1f}", height=2.5,
                         dxfattribs={"layer": "TEXT", "rotation": 90}).set_placement((sv - 1.2, y + hv + 4))
        bv = [bevels(Section(xq), n_ribs, i) for xq in (100.0, x_wide, 400.0)]
        txt = (f"{label}: length {s[-1]:.1f}, max width {2*h.max():.1f} | bevel at widest "
               f"{bv[1][0]:.2f} / {bv[1][1]:.2f} deg (x100: {bv[0][0]:.2f}/{bv[0][1]:.2f}, "
               f"x400: {bv[2][0]:.2f}/{bv[2][1]:.2f})")
        msp.add_text(txt, height=4, dxfattribs={"layer": "TEXT"}).set_placement((0, y - max_half - 12))
        summary.append((label, s[-1], 2 * h.max(), bv[1]))
        y -= pitch
    notes = [
        f"OUD BOWL RIB TEMPLATES - {n_ribs} RIBS - body {BODY_LENGTH:.0f} x {MAX_WIDTH:.0f} x {MAX_DEPTH:.0f} deep",
        f"thickness {RIB_THICKNESS}; outer-skin outlines; neck end left (x={NECK_TRIM:.0f}), tail right",
        "bevel = angle of joint face from square (bass-side edge / treble-side edge)",
        "outlines are net size at the trim lines - add allowance before cutting",
    ]
    for k, line in enumerate(notes):
        msp.add_text(line, height=5, dxfattribs={"layer": "TEXT"}).set_placement((0, max_half + 40 - 9 * k + 27))
    doc.saveas(path)
    return summary


def write_section_dxf(n_ribs, path):
    x = BODY_LENGTH * WIDEST_AT
    sec = Section(x)
    doc = ezdxf.new("R2010", setup=True)
    doc.units = ezdxf.units.MM
    doc.layers.add("RIBS", color=7)
    doc.layers.add("SOUNDBOARD", color=1)
    doc.layers.add("TEXT", color=3)
    msp = doc.modelspace()
    for i in range(n_ribs):
        th = sec.rib_theta(n_ribs, i, 24)
        pts = [tuple(p) for p in sec.outer(th)] + [tuple(p) for p in sec.inner(th)[::-1]]
        msp.add_lwpolyline(pts, close=True, dxfattribs={"layer": "RIBS"})
    msp.add_line((-sec.a - 10, 0), (sec.a + 10, 0), dxfattribs={"layer": "SOUNDBOARD"})
    msp.add_text(f"{n_ribs}-rib section at x={x:.0f} mm: {2*sec.a:.0f} wide x {sec.b:.0f} deep, "
                 f"rib width {sec.perimeter/n_ribs:.1f}", height=5,
                 dxfattribs={"layer": "TEXT"}).set_placement((-sec.a, 12))
    doc.saveas(path)


# ---- main --------------------------------------------------------------------
def build(n_ribs, out_root):
    out = Path(out_root) / f"{n_ribs}_ribs"
    out.mkdir(parents=True, exist_ok=True)
    for old in out.glob("*"):
        old.unlink()
    ribs = make_ribs(n_ribs)
    for i, r in enumerate(ribs):
        cq.exporters.export(cq.Workplane().add(r), str(out / f"rib_{i+1:02d}_of_{n_ribs}.step"))
    asm = cq.Assembly(name=f"oud_bowl_{n_ribs}_ribs")
    colours = [cq.Color(0.80, 0.62, 0.40), cq.Color(0.35, 0.18, 0.10)]
    for i, r in enumerate(ribs):
        asm.add(r, name=f"rib_{i+1:02d}", color=colours[i % 2])
    asm.export(str(out / f"bowl_{n_ribs}_ribs_assembly.step"))
    summary = write_templates_dxf(n_ribs, out / f"ribs_{n_ribs}_templates.dxf")
    write_section_dxf(n_ribs, out / f"bowl_{n_ribs}_section.dxf")
    return ribs, summary


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ribs", type=int, nargs="+", default=[21, 7])
    ap.add_argument("--out", default=str(Path(__file__).parent / "out"))
    args = ap.parse_args()
    for n in args.ribs:
        ribs, summary = build(n, args.out)
        print(f"== {n} ribs ==")
        for label, L, W, bv in summary:
            print(f"  {label:28s} length {L:6.1f}  max width {W:5.1f}  bevel@widest {bv[0]:5.2f}/{bv[1]:5.2f} deg")
