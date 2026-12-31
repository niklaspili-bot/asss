#!/usr/bin/env python3
"""Solid rib unfolding: bent ribs and their exact flat blanks, both as solids.

Works for any lute-family bowl whose cross-section keeps one shape and is only
scaled along the body axis (oud, laouto, lute). See README.md for the method.

    python3 rib_unfold.py laouto            # 23 ribs, 495 x 380 x 200
    python3 rib_unfold.py oud --ribs 21     # 500 x 400 x 130
    python3 rib_unfold.py oud --ribs 7 --thickness 3 --filet 0.6

Axes, bent ribs: x along the body, y across, z up; the soundboard is z = 0.
Axes, flat ribs: x along the rib, z = 0 is the OUTER skin (on the machine
table), z = thickness is the INNER skin, so every bevel is open to the cutter.
"""
import argparse
import math
from dataclasses import dataclass, field
from pathlib import Path

import cadquery as cq
import ezdxf
import numpy as np
from OCP.BRepBuilderAPI import (BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace,
                                BRepBuilderAPI_MakeWire, BRepBuilderAPI_Sewing)
from OCP.BRepFill import BRepFill
from OCP.BRepGProp import BRepGProp
from OCP.GeomAPI import GeomAPI_Interpolate
from OCP.GProp import GProp_GProps
from OCP.ShapeFix import ShapeFix_Solid
from OCP.TColgp import TColgp_HArray1OfPnt
from OCP.TColStd import TColStd_HArray1OfReal
from OCP.TopAbs import TopAbs_SHELL
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt
from scipy.optimize import brentq, least_squares
from scipy.spatial import cKDTree


# ---- bowl description --------------------------------------------------------
@dataclass
class Bowl:
    """x, h: soundboard outline (half width h at x), x strictly increasing.
    dx, dh: its tangent, any length (keep it analytic: ends can be vertical).
    x, h must reach a little past [start, end] so offsets can be interpolated.
    """
    name: str
    x: np.ndarray
    h: np.ndarray
    dx: np.ndarray
    dh: np.ndarray
    half_width: float
    depth: float
    start: float                 # index range of the ribs, given as x ...
    end: float
    trim_end: float              # ... and where they are trimmed on assembly
    exponent: float = 2.0        # section superellipse: 2 = ellipse, >2 = flat back
    side_rib: float = 0.0        # width of the two ribs at the soundboard, 0 = equal
    stations: tuple = field(default_factory=tuple)
    start_h: float = 0.0         # if set, ribs start where h reaches this value


def laouto():
    """Cretan laouto: blunt superellipse tail, parabolic shoulders. x = 0 at the tail."""
    L, W, XM, WN, M = 495.0, 190.0, 130.0, 30.0, 3.6
    t = np.linspace(1e-3, np.pi / 2, 60000)
    e = 2 / M
    x1, h1 = XM * (1 - np.cos(t) ** e), W * np.sin(t) ** e
    dx1, dh1 = XM * np.sin(t), W * np.sin(t) ** (e - 1) * np.cos(t) ** (2 - e)
    x1[-1], dh1[-1] = XM, 0.0
    x2 = np.linspace(XM, L + 14, 20001)[1:]
    q = (x2 - XM) / (L - XM)
    return Bowl("laouto", np.r_[x1, x2], np.r_[h1, W - (W - WN) * q ** 2],
                np.r_[dx1, np.ones_like(x2)], np.r_[dh1, -2 * (W - WN) * q / (L - XM)],
                W, 200.0, 0.0, L + 12, L, exponent=2.8, side_rib=50.0,
                stations=(50, 130, 250, 350, 450, 495), start_h=20.0)


def oud():
    """Same outline as ../oud_ribs/generate.py. x = 0 at the neck."""
    L, W, wide = 500.0, 200.0, 0.60
    p = math.log(0.5) / math.log(wide)
    # u = (x/L)^p, h = W*sqrt(1-(2u-1)^2); with 2u-1 = -cos(a): h = W*sin(a)
    a = np.linspace(0.02, np.pi - 0.02, 80000)
    u = (1 - np.cos(a)) / 2
    x, h = L * u ** (1 / p), W * np.sin(a)
    return Bowl("oud", x, h, L / p * u ** (1 / p - 1) * np.sin(a) / 2, W * np.cos(a),
                W, 130.0, 20.0, 492.0, 492.0, exponent=2.0,
                stations=(50, 100, 200, 300, 400, 450))


PRESETS = {"laouto": (laouto, 23), "oud": (oud, 21)}


# ---- geometry ----------------------------------------------------------------
class RibSet:
    def __init__(self, bowl, n_ribs, thickness=2.5, filet=0.0, samples=90):
        if n_ribs < 3 or n_ribs % 2 == 0:
            raise ValueError("use an odd number of ribs, 3 or more")
        self.b, self.n, self.t, self.filet, self.samples = bowl, n_ribs, thickness, filet, samples
        k = bowl.depth / bowl.half_width
        # the flat centre rib must sit at full depth, so scale the section slightly
        f = lambda s: self._polygon(s)[n_ribs // 2][1] * bowl.half_width - bowl.depth
        self.Q = self._polygon(brentq(f, k * 0.97, k * 1.35))
        d = np.diff(self.Q, axis=0)
        self.unit_width = np.hypot(*d.T)
        self.U = d / self.unit_width[:, None]                 # across each rib
        nrm = np.c_[self.U[:, 1], -self.U[:, 0]]
        nrm *= np.sign((nrm * self.Q[:-1]).sum(1))[:, None]
        self.N, self.P = nrm, (nrm * self.Q[:-1]).sum(1)      # outward normal, distance
        self._off = {}

    def _polygon(self, k):
        """Corners (y, depth) of the unit section, equal ribs, optional wide side ribs."""
        e, n, m = 2 / self.b.exponent, self.n, self.n // 2
        side = self.b.side_rib / self.b.half_width
        pt = lambda a: np.c_[np.sign(np.cos(a)) * abs(np.cos(a)) ** e, k * abs(np.sin(a)) ** e]
        full = lambda v: np.r_[0, v, np.pi - np.r_[0, v][::-1]]

        def res(v):
            w = np.hypot(*np.diff(pt(full(v)), axis=0).T)[:m + 1]
            return np.r_[w[0] - side, np.diff(w[1:])] if side else np.diff(w)
        s = least_squares(res, np.linspace(0, np.pi, n + 1)[1:m + 1], bounds=(1e-6, np.pi / 2),
                          xtol=1e-15, ftol=1e-15, gtol=1e-15)
        if abs(res(s.x)).max() > 1e-6:
            raise RuntimeError("could not divide the section into equal ribs")
        return pt(full(s.x))

    def offset(self, i, z):
        """Rib i's profile (x, r) moved z mm into the wood along its true normal."""
        if (i, z) not in self._off:
            b, p = self.b, self.P[i]
            d = np.hypot(b.dx, p * b.dh)
            self._off[i, z] = b.x + z * p * b.dh / d, p * b.h - z * b.dx / d
        return self._off[i, z]

    def edge(self, i, j, z, idx):
        """Position across rib i of its joint with rib j at depth z (j None: soundboard)."""
        x, r = (a[idx] for a in self.offset(i, z))
        if j is None:
            n2, r2 = np.array([0.0, 1.0]), np.zeros_like(x)
        else:
            n2, r2 = self.N[j], np.interp(x, *self.offset(j, z))
        return np.linalg.solve(np.array([self.N[i], n2]), np.array([r, r2])).T @ self.U[i]

    def rib(self, i):
        """Matched samples of rib i: s = neutral-axis length, o/i = outer/inner (x, r, v0, v1)."""
        b = self.b
        xm, rm = self.offset(i, self.t / 2)
        s = np.r_[0, np.cumsum(np.hypot(np.diff(xm), np.diff(rm)))]
        if b.start_h:
            a = np.searchsorted(b.h[:b.h.argmax()], b.start_h)
        else:
            a = np.searchsorted(b.x, b.start)
        e = min(np.searchsorted(b.x, b.end), len(b.x) - 1)
        idx = np.unique(np.searchsorted(s, np.linspace(s[a], s[e], self.samples)).clip(a, e))
        out = {"s": s[idx] - s[idx[0]], "x0": b.x[idx]}
        for key, z in (("o", 0.0), ("m", self.t / 2), ("i", self.t)):
            v0 = self.edge(i, i - 1 if i else None, z, idx)
            v1 = self.edge(i, i + 1 if i < self.n - 1 else None, z, idx)
            v0 = v0 + (self.filet / 2 if i else 0)
            v1 = v1 - (self.filet / 2 if i < self.n - 1 else 0)
            x, r = self.offset(i, z)
            out[key] = (x[idx], r[idx], v0, v1)
        return out

    def bent_points(self, i, rib):
        def p3(x, r, v):
            y = np.outer(r, self.N[i]) + np.outer(v, self.U[i])
            return np.c_[x, y[:, 0], -y[:, 1]]
        (xo, ro, o0, o1), (xi, ri, i0, i1) = rib["o"], rib["i"]
        return [p3(xo, ro, o0), p3(xo, ro, o1), p3(xi, ri, i1), p3(xi, ri, i0)]

    def flat_points(self, i, rib):
        """Same four edges, flat. Not mirrored: bending the blank gives the 3D rib."""
        s, t = rib["s"], self.t
        A, B, C, D = self.bent_points(i, rib)
        k = len(s) // 2
        tangent, across, inward = A[k + 1] - A[k], B[k] - A[k], D[k] - A[k]
        sign = np.sign(np.cross(tangent, across) @ inward)    # flat: x, sign*y, +z is inward
        lines = [(rib["o"][2], 0.0), (rib["o"][3], 0.0), (rib["i"][3], t), (rib["i"][2], t)]
        mid = sign * (rib["o"][2] + rib["o"][3]) / 2
        a = -math.atan2(mid[-1] - mid[0], s[-1])
        R = np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0], [0, 0, 1]])
        return [(np.c_[s, sign * v - mid[0], np.full_like(s, z)]) @ R.T for v, z in lines]

    def joint_gap_error(self, i, samples=3000):
        """Largest deviation of the gap between ribs i and i+1 from the filet thickness,
        outer and inner edge. Measured on points: a CAD boolean of two solids that
        share one face can hang."""
        keep, self.samples = self.samples, samples
        a, b = (self.bent_points(k, self.rib(k)) for k in (i, i + 1))
        self.samples = keep
        worst = 0.0
        for p, q in ((a[1], b[0]), (a[2], b[3])):
            p = p[20:-20:7]                                   # rib ends are not cut to one x
            j = cKDTree(q).query(p)[1].clip(1, len(q) - 2)
            best = np.full(len(p), np.inf)
            for c in (-1, 0):                                 # nearest of the two segments
                o, d = q[j + c], q[j + c + 1] - q[j + c]
                t = (((p - o) * d).sum(1) / (d * d).sum(1)).clip(0, 1)
                best = np.minimum(best, np.linalg.norm(p - o - t[:, None] * d, axis=1))
            worst = max(worst, abs(best - self.filet).max())
        return worst

    def seam_mismatch(self, i, samples=3000):
        """Difference in flat length of the seam shared by ribs i and i+1 (mid thickness),
        between the same two x stations: rib ends are cut square to each rib, not to x."""
        keep, self.samples = self.samples, samples
        a, b = self.rib(i), self.rib(i + 1)
        self.samples = keep
        x0 = max(a["m"][0][0], b["m"][0][0]) + 5
        x1 = min(a["m"][0][-1], b["m"][0][-1]) - 5
        length = []
        for r, k in ((a, 3), (b, 2)):
            run = np.r_[0, np.cumsum(np.hypot(np.diff(r["s"]), np.diff(r["m"][k])))]
            length.append(np.diff(np.interp([x0, x1], r["m"][0], run))[0])
        return abs(length[0] - length[1])

    def bevels(self, rib):
        """Bevel of both edges in degrees from square, along the rib."""
        return (np.degrees(np.arctan((rib["i"][2] - rib["o"][2]) / self.t)),
                np.degrees(np.arctan((rib["o"][3] - rib["i"][3]) / self.t)))


# ---- solids ------------------------------------------------------------------
def _spline(P, u):
    a, k = TColgp_HArray1OfPnt(1, len(P)), TColStd_HArray1OfReal(1, len(P))
    for n, (p, v) in enumerate(zip(P, u), 1):
        a.SetValue(n, gp_Pnt(*map(float, p)))
        k.SetValue(n, float(v))
    c = GeomAPI_Interpolate(a, k, False, 1e-7)
    c.Perform()
    return BRepBuilderAPI_MakeEdge(c.Curve()).Edge()


def _line(a, b):
    return BRepBuilderAPI_MakeEdge(gp_Pnt(*map(float, a)), gp_Pnt(*map(float, b))).Edge()


def rib_solid(pts, u, planar=False):
    """Solid from four matched long edges. The shared parameter u keeps every
    ruling straight across the rib; planar=True makes true planes of the skins."""
    e = [_spline(p, u) for p in pts]
    sew = BRepBuilderAPI_Sewing(1e-3)
    for a in range(4):
        b = (a + 1) % 4
        if planar and a in (0, 2):
            p, q = pts[a], pts[b]
            w = BRepBuilderAPI_MakeWire(e[a], _line(p[-1], q[-1]), e[b], _line(q[0], p[0]))
            sew.Add(BRepBuilderAPI_MakeFace(w.Wire(), True).Face())
        else:
            sew.Add(BRepFill.Face_s(e[a], e[b]))
    for k in (0, -1):
        sew.Add(BRepFill.Face_s(_line(pts[0][k], pts[1][k]), _line(pts[3][k], pts[2][k])))
    sew.Perform()
    shell = TopoDS.Shell_s(TopExp_Explorer(sew.SewedShape(), TopAbs_SHELL).Current())
    s = cq.Solid(ShapeFix_Solid().SolidFromShell(shell))
    if s.Volume() < 0:
        s = cq.Solid(s.wrapped.Reversed())
    if not s.isValid():
        raise RuntimeError("invalid rib solid")
    return s


def volume(shape):
    """Accurate volume. Shape.Volume() is up to several % off on long thin splines."""
    g = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape.wrapped, g, 1e-6, False, False)
    return g.Mass()


# ---- build, check, export ----------------------------------------------------
def build(bowl, n_ribs, thickness=2.5, filet=0.0, out="out", check=True):
    rs = RibSet(bowl, n_ribs, thickness, filet)
    ribs = [rs.rib(i) for i in range(n_ribs)]
    bent = [rib_solid(rs.bent_points(i, r), r["s"]) for i, r in enumerate(ribs)]
    fpts = [rs.flat_points(i, r) for i, r in enumerate(ribs)]
    flat = [rib_solid(p, r["s"], planar=True) for p, r in zip(fpts, ribs)]
    rep = {}
    if check:
        ratio = [volume(a) / volume(b) for a, b in zip(bent, flat)]
        rep["bent/flat volume"] = max(abs(q - 1) for q in ratio)
        rep["seam length mismatch, mm"] = max(rs.seam_mismatch(i) for i in range(n_ribs - 1))
        rep["joint gap error, mm"] = max(rs.joint_gap_error(i) for i in range(n_ribs - 1))
        assert rep["bent/flat volume"] < 1e-3, rep
        assert rep["seam length mismatch, mm"] < 0.05, rep
        assert rep["joint gap error, mm"] < 0.02, rep

    out = Path(out) / f"{bowl.name}_{n_ribs}"
    out.mkdir(parents=True, exist_ok=True)
    for old in out.glob("*rib*"):
        old.unlink()
    tones = [cq.Color(0.34, 0.22, 0.14), cq.Color(0.66, 0.20, 0.12)]
    keep = cq.Workplane().box(bowl.trim_end, 2000, 2000, centered=(False, True, True)).val()
    a3, af = cq.Assembly(name=f"{bowl.name}_{n_ribs}_bent"), cq.Assembly(name=f"{bowl.name}_{n_ribs}_flat")
    doc = ezdxf.new("R2010")
    doc.units = ezdxf.units.MM
    for layer, col in (("OUTER_BOTTOM", 7), ("INNER_TOP", 5), ("STATIONS", 1), ("TEXT", 3)):
        doc.layers.add(layer, color=col)
    msp, grid, top = doc.modelspace(), np.linspace(0, min(r["s"][-1] for r in ribs), 200), None
    for i, (r, p) in enumerate(zip(ribs, fpts)):
        solid = bent[i]
        if bowl.trim_end < bowl.end:
            solid = solid.intersect(keep).Solids()[0]
        a3.add(solid, name=f"rib_{i+1:02d}", color=tones[i % 2])
        cq.exporters.export(cq.Workplane(obj=flat[i]), str(out / f"flat_rib_{i+1:02d}_of_{n_ribs}.step"))
        side = [np.interp(grid, q[:, 0], q[:, 1]) for q in p[:2]]         # nest with a 10 mm gap
        lo, hi = np.minimum(*side), np.maximum(*side)
        dy = 0.0 if top is None else (top - lo).max() + 10
        top = hi + dy
        af.add(flat[i].translate(cq.Vector(0, dy, 0)), name=f"flat_rib_{i+1:02d}", color=tones[i % 2])
        shift = np.array([0, dy])
        for a, b, layer in ((p[0], p[1], "OUTER_BOTTOM"), (p[3], p[2], "INNER_TOP")):
            msp.add_lwpolyline(np.r_[a[:, :2], b[::-1, :2]] + shift, close=True, dxfattribs={"layer": layer})
        for x in bowl.stations:
            if r["x0"][0] <= x <= r["x0"][-1]:
                k = np.interp(x, r["x0"], np.arange(len(r["x0"])))
                e0, e1 = ([np.interp(k, np.arange(len(q)), q[:, c]) for c in (0, 1)] for q in p[:2])
                msp.add_line(np.array(e0) + shift, np.array(e1) + shift, dxfattribs={"layer": "STATIONS"})
        end = (p[0][-1, :2] + p[1][-1, :2]) / 2 + shift
        msp.add_text(f"rib {i+1}", height=5, dxfattribs={"layer": "TEXT"}).set_placement(end + [5, -2.5])
    a3.export(str(out / "ribs_bent.step"))
    af.export(str(out / "ribs_flat.step"))
    doc.saveas(out / "ribs_flat.dxf")
    rows = []
    for i, (r, p) in enumerate(zip(ribs, fpts)):
        b0, b1 = rs.bevels(r)
        width = (r["o"][3] - r["o"][2]).max()
        board = np.ptp(np.r_[p[0][:, 1], p[1][:, 1]])
        rows.append((i + 1, r["s"][-1], width, board, b0.min(), b0.max(), b1.min(), b1.max()))
    return rs, rows, rep


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("bowl", choices=PRESETS)
    ap.add_argument("--ribs", type=int)
    ap.add_argument("--thickness", type=float, default=2.5)
    ap.add_argument("--filet", type=float, default=0.0, help="thickness of the strip between ribs")
    ap.add_argument("--out", default=str(Path(__file__).parent / "out"))
    ap.add_argument("--no-check", action="store_true")
    a = ap.parse_args()
    make, n = PRESETS[a.bowl]
    n = a.ribs or n
    _, rows, rep = build(make(), n, a.thickness, a.filet, a.out, not a.no_check)
    print("rib  length   width   board   bevel edge 0      bevel edge 1   (deg from square)")
    for r in rows[: n // 2 + 1]:
        print("%3d  %6.1f  %6.2f  %6.1f   %5.2f .. %5.2f    %5.2f .. %5.2f" % r)
    for k, v in rep.items():
        print(f"{k}: {v:.2g}")


if __name__ == "__main__":
    main()
