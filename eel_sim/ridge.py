"""Ridge and buried-heterostructure cross-sections: geometry, mesh, two-dimensional mode, threshold.

The stack is etched to a flat floor on both sides of a ridge. Each wall has its own angle, measured from the floor inside the
ridge: 90 degrees is vertical, less is wider at the base, more is undercut. An insulator of uniform thickness (measured at
right angles to the surface) covers the floor, the walls and the top, except for a contact opening on top; metal layers of
uniform thickness follow. In the opening they start on the semiconductor, and the outermost metal fills up to the flat top. Settings (structure.ridge):

    enabled, width_um, width_at ("top" | "floor"), etch_nm, angle_left_deg, angle_right_deg (None = same as left),
    insulator {material, x, y, thickness_nm}, opening_um, metals [{material, thickness_nm}] from the semiconductor outward,
    outside (material), unpumped_alpha_cm, cladding_nm,
    spreading, spread_um, spread_gain, antiguiding, antiguiding_factor, alpha0_cm,
    kind ("ridge" | "buried"), cover_nm, fill {material, blocking ("si" | "pn"), lower_nm, doping}

Some designs have a semi-infinite semiconductor on top. A ridge needs a surface, so that medium becomes a layer cladding_nm
thick. The etch depth is measured from the surface; None = 85% of the way to the first well.

Buried heterostructure (kind = "buried"): the stack is etched to a mesa that is narrow enough to hold the light, and another
semiconductor is regrown beside it. The layers from the surface down to cover_nm are grown over everything afterwards, so they
have no side walls and the surface is flat. width_at = "active" sets the width at the middle of the wells. The regrown material
is semi-insulating ("si", no doping absorption) or a blocking junction ("pn": p-type up to lower_nm above the mesa's foot, n-type
above). Metals lie flat on the surface; there is no insulator. All current is taken to pass through the wells in the mesa.
Blank etch_nm: 500 nm below the last well. Blank cover_nm: 300 nm above the first well.

The pumped wells are those inside the ridge, or under its foot when the etch stops above them. Wells beyond the foot get
neither gain nor loss, unless unpumped_alpha_cm gives them an absorption.

Two options, both off by default, follow model D of Redaelli et al. [1]:
  spreading    wells within spread_um of the foot, on each side, get enough current for spread_gain (1/2 in [1]) times the
               material gain under the ridge. Their gain and their current both count.
  antiguiding  carriers lower the index of the wells: dn = -(lam/4 pi) R (g + alpha0), with R = antiguiding_factor (the
               linewidth enhancement factor) and alpha0_cm the wells' absorption without carriers. Beyond the current dn = 0.
               Blank alpha0_cm: from the gain curve, g0 Ntr/(Ntr + Ns), its slope at transparency times Ntr.
With either, the mode is solved again as the gain rises, until the modal gain equals the losses. A mode may never get there.

[1] L. Redaelli, H. Wenzel, J. Piprek, T. Weig, S. Einfeldt, M. Martens, G. Luekens, U. T. Schwarz, M. Kneissl, "Index-antiguiding
    in narrow-ridge GaN-based laser diodes investigated by measurements of the current-dependent gain and index spectra and by
    self-consistent simulation," IEEE J. Quantum Electron. (2015), doi 10.1109/JQE.2015.2444662, arXiv:1603.02528.
"""
from __future__ import annotations

import copy
import math

import numpy as np

from . import fabry_perot, farfield, gain as _gain, materials, slab
from .structure import Layer, Structure

DEFAULTS = {"enabled": True, "width_um": 3.0, "width_at": "top", "etch_nm": None, "angle_left_deg": 90.0, "angle_right_deg": None,
            "insulator": {"material": "SiO2", "thickness_nm": 200.0}, "opening_um": None,
            "metals": [{"material": "Ti", "thickness_nm": 20.0}, {"material": "Au", "thickness_nm": 300.0}], "outside": "Air", "unpumped_alpha_cm": 0.0, "cladding_nm": 1500.0,
            "spreading": False, "spread_um": 1.0, "spread_gain": 0.5, "antiguiding": False, "antiguiding_factor": 4.0, "alpha0_cm": None,
            "kind": "ridge", "cover_nm": None, "fill": {"material": "InP", "blocking": "si", "lower_nm": 700.0, "doping": 1e18}}


def _num(v, name, lo=None, hi=None, strict=False):
    try:
        v = float(v)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be a number.")
    if not math.isfinite(v) or (lo is not None and (v <= lo if strict else v < lo)) or (hi is not None and v > hi):
        raise ValueError(f"{name} = {v:g} is out of range.")
    return v


class Ridge:
    """The cross-section's geometry in nm: x = 0 at the middle of the ridge's top, z = 0 at its top, z up."""

    def __init__(self, s: Structure):
        r = {**DEFAULTS, **(s.ridge or {})}
        self.notes, self.cap = [], False
        top = complex(np.atleast_1d(s.top.index(s.design_wavelength))[0])
        if top.real > 1.5 and top.imag < 0.5:
            s, self.cap = s.copy(), True
            c = copy.deepcopy(s.top)
            c.thickness, c.thickness_unit = _num(r["cladding_nm"], "The cladding thickness", 0, strict=True), "nm"
            s.stack.insert(0, c)
            s.top = Layer(name="Outside", material="Air", thickness=0)
            self.notes.append(f"{s.stack[0].name}, semi-infinite in the one-dimensional model, is {c.thickness:g} nm thick here (cladding thickness).")
        elif abs(top - 1) > 1e-9:
            self.notes.append(f"The one-dimensional model has {s.top.name} on top. The ridge uses its own insulator and metal instead.")
        self.s, self.r, self.lam = s, r, float(s.design_wavelength)
        self.flat = s.flatten()
        self.d = np.array([f.thickness_nm for f in self.flat])
        self.epi = float(self.d.sum())
        self.iface = -np.concatenate([[0.0], np.cumsum(self.d)])            # top face of each layer, then the substrate
        first = next((self.iface[j] for j, f in enumerate(self.flat) if f.layer.is_active), -self.epi)
        last = min((self.iface[j + 1] for j, f in enumerate(self.flat) if f.layer.is_active), default=-self.epi)
        self.buried = r["kind"] == "buried"
        if r["etch_nm"] in (None, ""):
            r["etch_nm"] = round(500 - last, -1) if self.buried else max(round(-0.85 * first, -1), 10.0)
        self.etch = _num(r["etch_nm"], "The etch depth", 0, strict=True)
        self.cover, self.fills = 0.0, []                                    # depth of the mesa's top; what is regrown beside it
        if self.buried:
            if r["cover_nm"] in (None, ""):
                r["cover_nm"] = max(round(-first - 300, -1), 0.0)
            self.cover = _num(r["cover_nm"], "The depth of the mesa's top", 0)
            if self.cover > -first + 1e-6 or self.etch < -last - 1e-6:
                raise ValueError(f"The mesa must hold all the wells: its top at most {-first:.4g} nm and its foot at least {-last:.4g} nm below the surface.")
            q = {**DEFAULTS["fill"], **(r["fill"] or {})}
            dop = _num(q["doping"] or 0, "The doping of the blocking layers", 0)
            side = lambda name, typ: Layer(name=name, material=q["material"], layer_type=typ, doping=dop, absorption_mode="doping")
            top, foot = -self.cover, -self.etch
            if q["blocking"] == "pn":
                mid = min(foot + _num(q["lower_nm"], "The thickness of the lower blocking layer", 0), top)
                self.fills = [(a, b, L) for a, b, L in ((foot, mid, side("p-type blocking layer", "p-type")), (mid, top, side("n-type blocking layer", "n-type"))) if b > a]
            else:
                self.fills = [(foot, top, Layer(name=f"Regrown {q['material']}", material=q["material"]))]
        elif self.etch > self.epi + 1e-6:
            raise ValueError(f"The etch depth ({self.etch:g} nm) is more than the layers' total thickness ({self.epi:.4g} nm).")
        aL = _num(r["angle_left_deg"], "The left wall angle", 30, 135)
        aR = aL if r["angle_right_deg"] in (None, "") else _num(r["angle_right_deg"], "The right wall angle", 30, 135)
        self.angle = (aL, aR)
        self.cot = tuple(0.0 if a == 90 else 1 / math.tan(math.radians(a)) for a in (aL, aR))
        self.sin = tuple(math.sin(math.radians(a)) for a in (aL, aR))
        w = 1000 * _num(r["width_um"], "The ridge width", 0, strict=True)
        at = {"floor": self.etch, "active": -0.5 * (first + last)}.get(r["width_at"], self.cover)
        high = self.etch - self.cover
        self.w_top = w - (at - self.cover) * sum(self.cot)
        if min(self.w_top, self.w_top + high * sum(self.cot)) < 50:
            raise ValueError(f"With these wall angles the {'mesa' if self.buried else 'ridge'} all but closes to a point. Make it wider, shallower or steeper.")
        ins = {} if self.buried else r["insulator"] or {}
        self.t_ins = _num(ins.get("thickness_nm") or 0, "The insulator thickness", 0)
        self.films = [dict(ins, thickness_nm=self.t_ins, kind="insulator")] if self.t_ins else []
        for m in r["metals"] or []:
            t = _num(m.get("thickness_nm") or 0, "A metal thickness", 0)
            if t:
                self.films.append(dict(m, thickness_nm=t, kind="metal"))
        self.c = np.concatenate([[0.0], np.cumsum([f["thickness_nm"] for f in self.films])])      # film faces from the surface
        o = r["opening_um"]
        o = self.w_top if o in (None, "") else 1000 * _num(o, "The contact opening", 0)
        self.opening = min(o, self.w_top) if self.t_ins else 0.0
        self.symmetric = aL == aR
        self.spread = 1000 * _num(r["spread_um"], "The spreading width", 0, 100) if r["spreading"] and not self.buried else 0.0
        self.spread_gain = _num(r["spread_gain"], "The gain beside the ridge", 0, 1) if self.spread else 0.0
        self.R = _num(r["antiguiding_factor"], "The antiguiding factor", 0, 50) if r["antiguiding"] else 0.0
        self.alpha0 = self._alpha0() if self.R else 0.0

    def _alpha0(self):
        a, ar = self.r["alpha0_cm"], self.s.active_region or {}
        if a not in (None, ""):
            return _num(a, "The wells' absorption without carriers", 0, 1e5)
        N = _gain.curve(ar["curve"]).get("N") if ar.get("curve") else None
        if not N:
            raise ValueError("Antiguiding needs the wells' absorption without carriers. This gain curve gives no carrier density to estimate it from, so please enter it.")
        a = N[2] * N[0] / (N[0] + N[1])
        self.notes.append(f"Antiguiding uses {a:.3g} cm^-1 for the wells' absorption without carriers, estimated from the gain curve.")
        return a

    # ---- walls: x of the surface (film = 0) or of a film face at height z
    def wall(self, side, z, c=0.0):
        if self.buried:                                             # upright lines above and below the mesa
            z, c = min(max(z, -self.etch), -self.cover) + self.cover, 0.0
        z = min(max(z, -self.etch), c)                              # above its own corner a face line just goes straight up
        out = self.w_top / 2 - z * self.cot[side] + c / self.sin[side]
        return -out if side == 0 else out

    @property
    def floor_width(self):
        return self.wall(1, -self.etch) - self.wall(0, -self.etch)

    def pumped_width(self):
        """Width of the pumped wells: the ridge at their height, or its foot when they lie below the floor (nm)."""
        z = [0.5 * (self.iface[j] + self.iface[j + 1]) for j, f in enumerate(self.flat) if f.layer.is_active]
        return float(np.mean([self.wall(1, v) - self.wall(0, v) for v in z]))

    def film_index(self, lat, z):
        """Which medium a point is in: 0 semiconductor, 1.. films, len(films) + 1 outside. lat: 0 inside the walls, k between film
        faces k-1 and k, len(films) + 1 beyond."""
        if z < -self.etch or self.buried and z < 0:
            return 0
        up = lambda h: 0 if h <= 0 else int(np.searchsorted(self.c[1:], h)) + 1
        return up(z) if self.buried else max(min(lat, up(z + self.etch)), up(z))

    def in_opening(self, z):
        """Which film fills the contact opening at height z above the ridge's top: the metals in order, the last one up to the flat
        outer face, or the outside when there are none."""
        if len(self.films) < 2:
            return len(self.films) + 1
        return min(int(np.searchsorted(self.c[1:] - self.c[1], z, "right")) + 1, len(self.films))

    # ---- drawing
    def outline(self, half_um=None, below_nm=None):
        X = 1000 * half_um if half_um else max(self.floor_width, self.w_top) / 2 + self.c[-1] * 1.5 + max(1000.0, 0.25 * self.w_top)
        b = below_nm or max(500.0, 0.25 * self.epi)
        zf, poly = -self.etch, []
        if self.buried:
            return self._buried_outline(X, b)
        for j, f in enumerate(self.flat):
            t, u = self.iface[j], self.iface[j + 1]
            if t > zf:
                v = max(u, zf)
                poly.append({"kind": "layer", "node": f.node - self.cap, "name": f.src.name, "active": bool(f.layer.is_active),
                             "x": [self.wall(0, t), self.wall(1, t), self.wall(1, v), self.wall(0, v)], "z": [t, t, v, v]})
            if u < zf:
                v = min(t, zf)
                poly.append({"kind": "layer", "node": f.node - self.cap, "name": f.src.name, "active": bool(f.layer.is_active), "x": [-X, X, X, -X], "z": [v, v, u, u]})
        poly.append({"kind": "substrate", "node": -1, "name": self.s.substrate.name, "x": [-X, X, X, -X],
                     "z": [-self.epi, -self.epi, -self.epi - b, -self.epi - b]})

        def face(c):
            lo, hi = min(zf + c, self.c[-1]), c
            pts = [(-X, zf + c)]
            for side, zz in ((0, (lo, hi)), (1, (hi, lo))):
                pts += [(self.wall(side, z, c), z) for z in zz]
            return pts + [(X, zf + c)]
        for k, f in enumerate(self.films):
            p = face(self.c[k + 1]) + face(self.c[k])[::-1]
            poly.append({"kind": f["kind"], "name": f["material"], "x": [a for a, _ in p], "z": [a for _, a in p]})
        if self.opening:
            o, h = self.opening / 2, [v for v in self.c[1:-1] - self.c[1] if v < self.c[-1]] + [float(self.c[-1])]
            for v, u in zip(h[:-1], h[1:]):                                          # what fills the contact opening
                k = self.in_opening(0.5 * (u + v))
                f = self.films[k - 1]
                poly.append({"kind": f["kind"], "name": f["material"], "fill": True, "x": [-o, o, o, -o], "z": [u, u, v, v]})
            if len(self.films) == 1:
                poly.append({"kind": "outside", "name": self.r["outside"], "x": [-o, o, o, -o], "z": [self.c[1], self.c[1], 0, 0]})
        return {"polygons": poly, "half_nm": X, "z_top": float(self.c[-1]), "z_bottom": -self.epi - b, "etch_nm": self.etch, "epi_nm": self.epi, "capped": self.cap, "w_top_um": self.w_top / 1000,
                "w_floor_um": self.floor_width / 1000, "w_pumped_um": self.pumped_width() / 1000}

    def _buried_outline(self, X, b):
        z1, z0, poly = -self.cover, -self.etch, []
        rows = [(self.iface[j], self.iface[j + 1], {"kind": "layer", "node": f.node - self.cap, "name": f.src.name, "active": bool(f.layer.is_active)})
                for j, f in enumerate(self.flat)]
        below = min(-self.epi, z0) - b
        rows.append((-self.epi, below, {"kind": "substrate", "node": -1, "name": self.s.substrate.name}))
        for t, u, what in rows:
            for hi, lo in ((t, max(u, z1)), (min(t, z1), max(u, z0)), (min(t, z0), u)):
                if hi - lo < 1e-9:
                    continue
                inside = z0 - 1e-9 <= lo and hi <= z1 + 1e-9
                x = [self.wall(0, hi), self.wall(1, hi), self.wall(1, lo), self.wall(0, lo)] if inside else [-X, X, X, -X]
                poly.append({**what, "x": x, "z": [hi, hi, lo, lo]})
        for lo, hi, L in self.fills:
            for side, e in ((0, -X), (1, X)):
                poly.append({"kind": "regrown", "node": None, "name": L.name, "material": L.material, "x": [e, self.wall(side, hi), self.wall(side, lo), e], "z": [hi, hi, lo, lo]})
        for k, f in enumerate(self.films):
            poly.append({"kind": f["kind"], "name": f["material"], "x": [-X, X, X, -X], "z": [self.c[k + 1], self.c[k + 1], self.c[k], self.c[k]]})
        return {"polygons": poly, "half_nm": X, "z_top": float(self.c[-1]), "z_bottom": below, "etch_nm": self.etch, "cover_nm": self.cover, "epi_nm": max(self.epi, self.etch),
                "capped": self.cap, "w_top_um": self.w_top / 1000, "w_floor_um": self.floor_width / 1000, "w_pumped_um": self.pumped_width() / 1000}

    # ---- indices
    def indices(self, lam):
        """(semiconductor layers, substrate and regrown layers; films and outside) at a wavelength."""
        semi = np.append(fabry_perot._indices(self.s, self.flat, lam)[1:], [complex(L.index(lam)) for _, _, L in self.fills])
        idx = lambda m: complex(np.atleast_1d(materials.index(m["material"], lam, m.get("x") or 0, m.get("y") or 0))[0])
        return semi, np.array([0] + [idx(f) for f in self.films] + [idx({"material": self.r["outside"]})])

    # ---- mesh
    def sideways(self, n_mode, pol, semi, film):
        """(index, wavenumber): the ridge's fundamental lateral mode in the effective-index approximation, where the solver
        starts looking, and the smallest lateral wavenumber (units of k0) with which light can decay or leak sideways into
        a slab mode of the etched stack, which sets the room the mesh needs at the sides."""
        zf = self.etch
        top = np.concatenate([[0.0], np.cumsum(self.d)])
        left = np.maximum(top[1:] - np.maximum(top[:-1], zf), 0)
        nl = len(self.d)
        below, sub = semi[:nl], semi[nl]
        if self.buried:                                            # the uncut layers, what is regrown, and the rest below
            above = np.maximum(np.minimum(top[1:], self.cover) - top[:-1], 0)
            below = np.concatenate([below, semi[nl + 1:][::-1], below])
            left = np.concatenate([above, [b - a for a, b, _ in self.fills][::-1], left])
        k = left > 0
        out = []
        if left.sum() > 1:
            try:
                out = slab.modes(np.concatenate([[film[-1]], film[1:-1][::-1], below[k], [sub]]),
                                 np.concatenate([[f["thickness_nm"] for f in self.films][::-1], left[k]]), self.lam, pol, max_modes=8)
            except ValueError:                                     # beside a mesa only absorbing contact layers may guide light
                if not self.buried:
                    raise
        lower = [m.n_eff.real for m in out if m.n_eff.real < n_mode]
        n_out = max(lower + [self._open(semi)] if self.buried else lower, default=min(sub.real, n_mode - 0.1))
        self.n_out = n_out                                         # light above this index is held by the ridge
        guess = slab.modes([n_out, n_mode, n_out], [0.5 * (self.w_top + self.floor_width)], self.lam, "TM" if pol == "TE" else "TE")
        n_ridge = guess[0].n_eff.real if guess else n_mode
        q = min([abs(n_ridge ** 2 - m.n_eff.real ** 2) ** 0.5 for m in out], default=1.0)
        return n_ridge, min(max(0.8 * q, 0.02), 0.3)

    def _open(self, semi):
        """Highest index into which light can escape from a buried mesa: the substrate or the thick material at its sides."""
        n = len(self.d)
        return float(max([semi[n].real] + [semi[n + 1 + i].real for i, (a, b, _) in enumerate(self.fills) if b - a > 2 * self.lam / semi[n + 1 + i].real]))

    def mesh(self, n_mode, q_side=0.17, refine=1.0):
        """Node coordinates, what fills each cell, and each cell's lateral zone. n_mode: roughly the mode's index; q_side: see
        sideways. They set how strongly the absorbing layers must act: a wave leaving at a grazing angle needs more."""
        side_pad = min(max(3.5 / (2 * np.pi * q_side), 3.0), 14.0)                   # wavelengths, about 3.5 decay lengths
        side_pad = max(side_pad, self.spread / self.lam + 1)
        lam, K = self.lam, len(self.films)
        semi, film = self.indices(lam)
        n_max = float(max(semi.real))
        h = lam / n_max / refine                                                    # cubic elements: ample across a guided mode
        hx = min(max(self.w_top / 10 / refine, h), 2 * lam / n_max)
        zf, ctop = -self.etch, self.c[-1]
        n_out = film[-1].real
        # rows
        lev = np.concatenate([self.iface, [zf], self.c, [-self.cover] + [b for _, b, _ in self.fills] if self.buried else zf + self.c, (self.c[1:-1] - self.c[1]) if self.opening else []])
        lev = np.unique(np.round(lev, 6))
        lev = lev[np.concatenate([[True], np.diff(lev) > 0.02])]
        z = [lev[0]]
        for a, b in zip(lev[:-1], lev[1:]):
            mid = 0.5 * (a + b)
            here = [self.film_index(k, mid) for k in (0, 0 if self.buried else K + 1)] + ([self.in_opening(mid)] if self.opening and 0 < mid < ctop else [])
            if a >= (0 if self.buried else zf) and any(self._skin(k, film) for k in here):
                z += list(_metal(a, b, lam, h))
            else:
                z += list(np.linspace(a, b, max(1, math.ceil((b - a) / h - 1e-6)) + 1)[1:])
        z = np.array(z)
        dn, pd = _outer(lam, h, 1.0), _outer(lam, min(lam / (2 * n_out), h), 0.5)
        z = np.concatenate([z[0] - dn[::-1], z, z[-1] + pd])
        # columns: signature functions of z
        fr = self.opening / self.w_top if self.opening else 1.0
        near = min(h, self.w_top / 2) / 5
        half = self.w_top / 2
        inner = _graded(0.0, half, hx, near)                                       # refined toward the wall
        if 0 < fr < 1 - 1e-6:
            inner = np.sort(np.append(inner[(np.abs(inner - fr * half) > near / 3) | (inner == 0) | (inner == half)], fr * half))
        inner = inner / half
        far = _outer(lam, None, side_pad, near=near, cap=max(hx, min(side_pad * lam / 5, 4 * h)))
        filmcols = [(k + 1, _metal(self.c[k], self.c[k + 1], lam, h) if self._skin(k + 1, film) else
                     np.linspace(self.c[k], self.c[k + 1], 1 + max(1, math.ceil((self.c[k + 1] - self.c[k]) / h)))[1:]) for k in range(0 if self.buried else K)]

        def offsets(side):                                                         # of the lines from the wall, and their zones
            p = [(c / self.sin[side], k) for k, cc in filmcols for c in cc]
            last = p[-1][0] if p else 0.0
            p += [(last + f, K + 1) for f in far]
            if self.spread and min(abs(a - self.spread) for a, _ in p) > 1:         # one line ends the current spreading
                i = next(i for i, (a, _) in enumerate(p) if a > self.spread)
                p.insert(i, (self.spread, p[i][1]))
            return p
        beside = [offsets(0), offsets(1)]
        if len(beside[0]) != len(beside[1]):
            raise ValueError("The two walls are too different for this spreading width. Change it slightly.")

        def side_lines(side, zz):
            return [self.wall(side, zz) + (-a if side == 0 else a) for a, _ in beside[side]]
        latL, lat = ([k for _, k in p] for p in beside)
        X = []
        for zz in z:
            xl, xr = self.wall(0, zz), self.wall(1, zz)
            mid = 0.5 * (xl + xr)
            right = list(inner * (xr - mid) + mid) if self.symmetric else \
                list(np.concatenate([-inner[:0:-1], inner]) * (xr - xl) / 2 + mid)
            row = right + side_lines(1, zz)
            if not self.symmetric:
                row = side_lines(0, zz)[::-1] + row
            X.append(row)
        X = np.array(X, complex)
        ni = len(inner) - 1
        lat = np.array([0] * ni + lat if self.symmetric else latL[::-1] + [0] * (2 * ni) + lat)
        Z = np.repeat(z[:, None], X.shape[1], 1).astype(complex)
        # what fills each cell: material number and whether its wells are pumped
        zc = 0.5 * (z[1:] + z[:-1])
        layer = np.clip(np.searchsorted(-self.iface, -zc, "right") - 1, 0, len(self.flat))
        layer = np.repeat(layer[:, None], len(lat), 1)
        for i, (a, b, _) in enumerate(self.fills):
            layer[np.ix_((zc > a) & (zc < b), lat != 0)] = len(self.flat) + 1 + i
        fi = np.array([[self.film_index(int(k), v) for k in lat] for v in zc])
        if self.opening:                                                             # the metals (or the outside) fill the contact opening
            xc = np.concatenate([0.5 * (inner[1:] + inner[:-1])] if self.symmetric else [-0.5 * (inner[1:] + inner[:-1])[::-1], 0.5 * (inner[1:] + inner[:-1])])
            i0 = 0 if self.symmetric else len(lat) // 2 - ni
            op = np.zeros(len(lat), bool)
            op[i0:i0 + len(xc)] = np.abs(xc) < fr
            for i in np.flatnonzero((zc > 0) & (zc < (ctop if K > 1 else self.c[1]))):
                fi[i, op] = self.in_opening(zc[i])
        code = np.where(fi == 0, layer, -fi)                               # >= 0 layer (last = substrate), < 0 film
        # absorbing layers: the coordinate gains an imaginary part that grows as the cube of the depth. A wave with transverse
        # wavenumber q k0 comes back weaker by exp(-2 q f), so f = 7/q leaves less than 1e-6 of its power.
        def stretch(s, q):
            f = min(max(7 / max(q, 1e-3), 12), 150) * lam / (2 * np.pi)
            return np.where(s > 0, (1 + 1j) * f * np.clip(s / lam, 0, 1) ** 3, 0)
        zlo, zhi = z[0] + lam, z[-1] - lam
        q = lambda n: abs(n.real ** 2 - n_mode ** 2) ** 0.5
        Z = Z + stretch(Z.real - zhi, q(film[-1])) - stretch(zlo - Z.real, q(semi[len(self.flat)]))
        off = np.zeros(X.shape[1])
        off[-_PML:] = np.arange(1, _PML + 1) / _PML * lam
        X = X + stretch(off, q_side)
        if not self.symmetric:
            X = X - stretch(off[::-1], q_side)
        return X, Z, code, lat

    def _skin(self, k, film):
        return 0 < k < len(film) and film[k].imag > 0.5


_PML = 5


def _graded(a, b, hmax, hend):
    """Points from a to b whose spacing falls to about hend at b."""
    steps, h, left = [], hend, b - a
    while left > 1e-9:
        steps.append(min(h, left))
        left -= steps[-1]
        h = min(h * 1.8, hmax)
    steps = np.array(steps)
    if len(steps) > 1 and steps[-1] < 0.5 * steps[-2]:
        steps[-2] += steps[-1]
        steps = steps[:-1]
    p = np.concatenate([[a], a + np.cumsum(steps[::-1])])
    p[-1] = b
    return p


def _metal(a, b, lam, h):
    """Points after a, up to b, in a metal: the field dies out within about lam/20 of its surface, so the steps grow from there."""
    p, step = [a], lam / 25
    while p[-1] < b - 1e-9:
        p.append(min(p[-1] + step, b))
        step = min(2.5 * step, h)
    if len(p) > 2 and p[-1] - p[-2] < 0.4 * (p[-2] - p[-3]):
        del p[-2]
    return np.array(p[1:])


def _outer(lam, h, pad, near=None, cap=None):
    """Distances of the node lines beyond the structure: pad wavelengths of space, then one wavelength of absorbing layer."""
    if near is None:
        p = np.linspace(0, pad * lam, max(1, math.ceil(pad * lam / h)) + 1)[1:]
    else:
        q, step, p = 0.0, near, []
        while q < pad * lam - 1e-6:
            q = min(q + step, pad * lam)
            p.append(q)
            step = min(step * 1.6, cap)
        p = np.array(p)
    return np.concatenate([p, p[-1] + lam * np.arange(1, _PML + 1) / _PML])


def _eps(code, semi, film, pumped=None, extra=0.0):
    n = np.where(code >= 0, semi[np.maximum(code, 0)], film[np.maximum(-code, 0)])
    if pumped is not None and np.any(extra):
        n = n + 1j * extra * pumped
    return n ** 2


def _nodes(f):
    """Sign changes of a real profile, ignoring the parts below 5% of its peak."""
    g = f[np.abs(f) > 0.05 * np.max(np.abs(f))]
    return int(np.sum(g[1:] * g[:-1] < 0))


def analyze(s: Structure, count=None, refine=1.0, grid=(181, 161), every=False):
    """The lasing mode of the ridge (cavity["lateral_mode"], 0 = fundamental) and the threshold it gives: (results, field, outline).
    every: a list with one such tuple for each lateral mode found, from the same solution."""
    from .fem2d import CrossSection
    materials.set_temperature(s.temperature)
    g = Ridge(s)
    c, lam, r = s.cavity or {}, g.lam, g.r
    pol = str(c.get("polarization") or "TE").upper()
    act = np.array([f.layer.is_active for f in g.flat] + [False] * (1 + len(g.fills)))
    if not act.any():
        raise ValueError("The structure has no active layers.")
    semi, film = g.indices(lam)
    # one-dimensional mode under the ridge: where to look for the two-dimensional ones
    over = [(film[k + 1], f["thickness_nm"]) for k, f in enumerate(g.films) if f["kind"] == "metal" or g.opening < 0.5 * g.w_top][::-1]
    sl = slab.modes(np.concatenate([[film[-1]], [n for n, _ in over], semi[:len(g.flat) + 1]]), np.concatenate([[t for _, t in over], g.d]), lam, pol, max_modes=8)
    if not sl:
        raise ValueError(f"The layers under the ridge do not guide a {pol} mode at {lam:g} nm.")
    k1 = len(over) + 1
    share = [float(m.overlap[k1:-1][act[:len(g.flat)]].sum()) for m in sl]
    n1 = sl[int(np.argmax(share))]
    n_ridge, q_side = g.sideways(n1.n_eff.real, pol, semi, film)
    X, Z, code, lat = g.mesh(n_ridge, q_side, refine)
    wells = (code >= 0) & act[np.maximum(code, 0)]
    foot = np.where(np.add.outer(np.zeros(len(code)), lat) == 0, True, False)
    xm = 0.25 * (X[1:, 1:] + X[1:, :-1] + X[:-1, 1:] + X[:-1, :-1]).real
    near = np.maximum(xm - g.wall(1, -g.etch), g.wall(0, -g.etch) - xm) < g.spread
    pumped, spread, idle = wells & foot, wells & ~foot & near, wells & ~foot & ~near
    carriers = bool(g.spread or g.R)                                      # follow the mode to threshold
    ua = float(r.get("unpumped_alpha_cm") or 0.0) * 1e-7 * lam / (4 * np.pi)
    e = _eps(code, semi, film, idle, ua)
    eps = np.repeat(e[:, :, None], 3, 2)
    k0 = 2 * np.pi / lam
    n_well = np.where(wells, np.sqrt(e), 0).ravel()
    zw = float(np.mean([0.5 * (g.iface[j] + g.iface[j + 1]) for j in np.flatnonzero(act)]))
    xw = np.linspace(0 if g.symmetric else X[0].real.min() * 0.9, X.real.max() * 0.9, 600)
    if zw > -g.etch:                                                      # count nodes in the semiconductor only: E_x changes sign in a metal
        xw = np.linspace(0 if g.symmetric else 0.95 * g.wall(0, zw), 0.95 * g.wall(1, zw), 400)
    solvers = [(CrossSection(X, Z, eps, lam, wall), wall) for wall in (("electric", "magnetic") if g.symmetric else ("electric",))]
    share1 = max(share) * n1.n_eff.real / float(np.real(semi[np.flatnonzero(act)]).mean())
    # modes with light in the pumped wells and the chosen polarization, highest index first. Where the substrate also
    # carries light at this index, its waves crowd out the ridge's mode, so look wider when nothing good turns up.
    for many in ([count] if count else [min(3 + int(g.w_top / 4000), 7), 20]):
        rows = []
        for cs, wall in solvers:
            for m in cs.solve(n_ridge + 1e-5, many, keep=carriers):
                q = m.weight.sum(1)
                gam = float(np.real(np.sum(q[pumped.ravel()] * n_well[pumped.ravel()]) / m.n_eff))     # modal gain per material gain
                rows.append({"cs": cs, "wall": wall, "m": m, "gamma": gam, "te": float(m.energy[:, 0].sum() / m.energy.sum()),
                             "loss_cm": 2 * k0 * m.n_eff.imag * 1e7})
        good = [a for a in rows if (a["te"] > 0.5) == (pol == "TE")]
        best = max([a["gamma"] for a in good], default=0)
        if best > 0.25 * share1:
            break
    # a mode just past its cutoff spreads far beyond the ridge, so it has little light in the pumped wells but is still held
    held = lambda a: a["m"].n_eff.real > g.n_out + 1e-5 and a["loss_cm"] - float(a["cs"].absorbed(a["m"]).sum()) * k0 * 1e7 < 0.5
    good = sorted([a for a in good if a["gamma"] > 1e-9 and (a["gamma"] > 0.35 * best or (a["gamma"] > 0.05 * best and held(a)))], key=lambda a: -a["m"].n_eff.real)
    if not good:
        raise ValueError(f"No {pol} mode of the ridge has its light in the wells.")
    seen, modes = set(), []
    for a in good:
        E = a["cs"].sample(a["m"], xw, [zw])[0 if pol == "TE" else 1, 0]
        E = np.real(E * np.exp(-1j * np.angle(E[np.argmax(np.abs(E))])))
        odd = a["wall"] == ("magnetic" if pol == "TE" else "electric")
        a["order"] = int(2 * _nodes(E) + odd if g.symmetric else _nodes(E))
        if a["order"] not in seen:
            seen.add(a["order"])
            modes.append(a)
    modes.sort(key=lambda a: a["order"])
    for i in range(1, len(modes)):                                        # after a gap come waves that the ridge does not hold
        if modes[i]["order"] > modes[i - 1]["order"] + 2:
            del modes[i:]
            break
    if carriers:
        R0 = ((modes[0]["m"].n_eff.real - 1) / (modes[0]["m"].n_eff.real + 1)) ** 2
        R1, R2 = (R0 if c.get(x) in (None, "") else float(c[x]) for x in ("R1", "R2"))
        L = _num(c.get("length_um") or 500.0, "The cavity length", 0, strict=True)
        need = fabry_perot.cavity(float(c.get("alpha_extra_cm") or 0), 1.0, L, R1, R2, 1.0)["modal_gain_th"]
        for a in modes:
            _to_threshold(g, a, e, pumped.ravel(), spread.ravel(), need, _gain.well_carriers(g.s))
    out = lambda a: _result(g, a, modes, code, semi, film, e, pumped, idle, n1, grid, c, pol)
    want = int(c.get("lateral_mode") or 0)
    pick = next((a for a in modes if a["order"] == want), None)
    if pick is None or every:
        if modes[0]["order"] > 2:
            raise ValueError("This ridge does not hold a mode: the light spreads into the substrate. Try a wider ridge, a shallower etch or a thicker waveguide.")
        if every:
            return [out(a) for a in modes]
        raise ValueError(f"Lateral mode {want} was not found. The ridge has modes {', '.join(str(a['order']) for a in modes)}.")
    return out(pick)


def _to_threshold(g, a, e, pumped, spread, need, w=None):
    """Raise the gain of the wells, with the index change that carriers bring, until the mode's net gain is `need` (cm^-1).
    w: absorption by the carriers in the wells (gain.well_carriers), taken off the gain of each well at its own density.
    Replaces a["m"] by the mode there, and adds g_th (None if the net gain never gets that high) and the curve."""
    from .fem2d import Follow
    cs, e = a["cs"], e.ravel()
    c = g.lam * 1e-7 / (4 * np.pi)
    n0 = np.sqrt(e)
    parts = [(f, x, np.flatnonzero(mask & (n0 == x))) for f, mask in ((1.0, pumped), (g.spread_gain, spread)) for x in np.unique(n0[mask])]
    fol = Follow(cs, a["m"], [p[2] for p in parts])

    held = (lambda x: _gain.well_absorption(w, x)[0]) if w else (lambda x: 0.0)

    def change(gm, on=1.0):
        dn = [-c * (g.R * (f * gm + on * g.alpha0) + 1j * (f * gm - held(f * gm))) for f, _, _ in parts]
        return np.array([(x + v) ** 2 - x ** 2 for (_, x, _), v in zip(parts, dn)])

    def go(goal):
        """Along a straight line to the changes `goal`, in as many steps as it takes. Net gain there, or None."""
        start, t, dt = fol.d, 0.0, 1.0
        while t < 1 - 1e-9:
            ne = fol.to(start + min(t + dt, 1.0) * (goal - start))
            if ne is None:
                dt /= 2
                if dt < 0.03:
                    return None
            else:
                t += dt
        return -4 * np.pi / g.lam * 1e7 * fol.n_eff.imag

    net = go(change(0.0))
    curve, best = [], None
    if net is not None:
        curve = [(0.0, net)]
        g0 = max((need + max(a["loss_cm"], 0)) / a["gamma"], 1.0)
        step, x = g0 / 4, 0.0
        best = (net, fol.state())
        while len(curve) < 40:
            net = go(change(x + step))
            if net is None:
                break
            x += step
            curve.append((x, net))
            if net >= need:                                              # between the last two points: false position
                lo, hi = curve[-2], curve[-1]
                for _ in range(12):
                    x = lo[0] + (hi[0] - lo[0]) * (need - lo[1]) / (hi[1] - lo[1])
                    net = go(change(x))
                    if net is None or abs(net - need) < 1e-4 * need:
                        break
                    lo, hi = ((x, net), hi) if net < need else (lo, (x, net))
                curve = sorted(curve + [(x, net)])
                best = (net, None)
                break
            if net > best[0]:
                best = (net, fol.state())
            elif len(curve) > 6 and curve[-1][1] < curve[-2][1] < curve[-3][1]:
                break                                                    # past its highest value
            if len(curve) > 6:
                step *= 1.25
    found = bool(best and best[1] is None and net is not None)
    if best and not found and best[1] is not None:
        fol.back(best[1])
    a["curve"], a["need"] = curve, need
    if not curve:                                                        # lost before any gain: keep the mode without carriers
        a.update(g_th=None, best=None)
        return
    gm = x if found else next(p[0] for p in curve if p[1] == best[0])
    m = fol.mode()
    k0 = 2 * np.pi / g.lam
    base = np.sum(cs.eps.imag * m.energy, 1) / m.power * k0 * 1e7        # absorption without the gain
    diff = cs.absorbed(m) * k0 * 1e7 - base                              # minus the gain of each cell
    total = 2 * k0 * m.n_eff.imag * 1e7
    a.update(m=m, base=base, loss_cm=total - float(diff.sum()), g_th=gm if found else None, best=None if found else best[0])
    if w:                                                                # share of each part, from its gain less its absorption
        G = [(f, float(-diff[at].sum()) / ((f * gm - held(f * gm)) or 1e-9)) for f, _, at in parts]
        a["carriers"] = sum(q * held(f * gm) for f, q in G), _gain.well_absorption(w, gm)[1]
        if gm:
            a["gamma"], a["gamma_side"] = sum(f * q for f, q in G), sum(f * q for (f, q), p in zip(G, parts) if spread[p[2][0]])
    elif gm:
        a["gamma"], a["gamma_side"] = float(-diff.sum() / gm), float(-diff[spread].sum() / gm)


def _result(g, a, modes, code, semi, film, e, pumped, idle, n1, grid, c, pol):
    s, lam, cs, m = g.s, g.lam, a["cs"], a["m"]
    k0 = 2 * np.pi / lam
    total = a["loss_cm"]
    lost = lambda b: b["base"] if "base" in b else b["cs"].absorbed(b["m"]) * k0 * 1e7       # cm^-1 from each cell
    cells = lost(a)
    cc = code.ravel()
    en = m.energy.sum(1) / m.energy.sum()
    rows = []
    names, order = {}, []
    for j, f in enumerate(g.flat):
        names.setdefault(f.node, (f.src.name, []))[1].append(j)
    for node, (name, js) in names.items():
        k = np.isin(cc, js)
        rows.append({"name": name, "node": node - g.cap, "kind": "layer", "alpha_cm": cells[k].sum(), "overlap": en[k].sum()})
    k = cc == len(g.flat)
    rows.append({"name": s.substrate.name, "node": "sub", "kind": "substrate", "alpha_cm": cells[k].sum(), "overlap": en[k].sum()})
    for i, (_, _, L) in enumerate(g.fills):
        k = cc == len(g.flat) + 1 + i
        rows.append({"name": L.name, "node": None, "kind": "regrown", "alpha_cm": cells[k].sum(), "overlap": en[k].sum()})
    for i, f in enumerate(g.films):
        k = cc == -(i + 1)
        rows.append({"name": f["material"], "node": None, "kind": f["kind"], "alpha_cm": cells[k].sum(), "overlap": en[k].sum()})
    k = cc == -(len(g.films) + 1)
    rows.append({"name": g.r["outside"], "node": None, "kind": "outside", "alpha_cm": cells[k].sum(), "overlap": en[k].sum()})
    absorbed = float(cells.sum())
    # group index from the derivative of eps, for a fixed mode
    dl = 1e-3 * lam
    de = (_eps(code, *g.indices(lam + dl)) - _eps(code, *g.indices(lam - dl))) / (2 * dl)
    n_g = float(np.real(np.sum((e - lam / 2 * de).ravel() * m.weight.sum(1)) / m.n_eff))
    R0 = ((m.n_eff.real - 1) / (m.n_eff.real + 1)) ** 2
    R1, R2 = (R0 if c.get(x) in (None, "") else float(c[x]) for x in ("R1", "R2"))
    extra = float(c.get("alpha_extra_cm") or 0.0)
    L = _num(c.get("length_um") or 500.0, "The cavity length", 0, strict=True)
    am = fabry_perot.cavity(0.0, 1.0, L, R1, R2, 1.0)["alpha_m"]
    w = _gain.well_carriers(s)
    for b in modes:
        if w and "carriers" not in b:
            b["carriers"] = _gain.carrier_loss(w, b["gamma"], b["loss_cm"] + extra + am)
    held, N_wells = a.get("carriers") or (0.0, None)
    res = fabry_perot.cavity(total + extra + held, a["gamma"], L, R1, R2, n_g, float(c.get("eta_i") or 0.8), lam)
    res.update(n_eff=m.n_eff.real, n_eff_imag=m.n_eff.imag, polarization=pol, lateral_mode=a["order"], length_um=L, R1=R1, R2=R2, R_plane_wave=R0,
               width_um=g.pumped_width() / 1000, wavelength=lam, layers=rows, alpha_absorption=absorbed, alpha_leakage=total - absorbed, alpha_extra=extra, alpha_carriers=held, N_wells=N_wells,
               overlap_pumped=float(en[pumped.ravel()].sum()), overlap_idle=float(en[idle.ravel()].sum()), te_fraction=a["te"],
               slab_n_eff=n1.n_eff.real, unknowns=int(cs.ndof),
               modes=[{"order": b["order"], "n_eff": b["m"].n_eff.real, "loss_cm": b["loss_cm"], "gamma": b["gamma"],
                       "leakage_cm": b["loss_cm"] - float(lost(b).sum())} for b in modes])
    for b, src in zip(res["modes"], modes):
        b["g_th"] = src["g_th"] if "curve" in src else (b["loss_cm"] + extra + (src.get("carriers") or (0.0,))[0] + res["alpha_m"]) / b["gamma"]
    if "curve" in a:
        res.update(gain_curve=[list(p) for p in a["curve"]], modal_gain_needed=a["need"], gamma_side=a.get("gamma_side", 0.0), alpha0=g.alpha0,
                   index_change=-lam * 1e-7 / (4 * np.pi) * g.R * ((a["g_th"] or 0) + g.alpha0))
        if g.spread and g.etch < -min(g.iface[j] for j, f in enumerate(g.flat) if f.layer.is_active):
            res["side"] = [2 * g.spread / 1000, g.spread_gain]
        if a["g_th"] is None:
            for q in ("g_th", "eta_d", "slope_1_W_per_A", "slope_2_W_per_A", "tau_p_ps"):
                res[q] = None
            res["no_threshold"] = True
    res["warnings"] = g.notes + _warnings(g, res) + (_gain.carrier_warnings(w, extra) if w else [])
    if (s.active_region or {}).get("curve") and res["g_th"] is not None and s.active_region.get("enabled", True):
        try:
            res["active_model"] = _gain.report(s, res)
        except (ValueError, OverflowError) as err:
            res["active_model"] = {"error": str(err)}
    res["far_field"] = _far_field(g, a, cs, m)
    # field for the plot
    o = g.outline()
    half = o["half_nm"]
    xs = np.linspace(-half, half, grid[0])
    zs = np.linspace(-o["epi_nm"] - 0.5 * (o["z_top"] - o["z_bottom"] - o["epi_nm"]), o["z_top"] + 100, grid[1])
    E = _field(g, a, xs, zs)
    I = np.sum(np.abs(E) ** 2, axis=0)
    return res, {"x": xs, "z": zs, "I": I / I.max(), "E": E}, o


def _field(g, a, xs, zs):
    """E of a mode on a grid of the whole cross-section; for a symmetric one, the solved half is mirrored."""
    if not g.symmetric:
        return a["cs"].sample(a["m"], xs, zs)
    E = a["cs"].sample(a["m"], np.abs(xs), zs)
    E[1:, :, xs < 0] *= -1                                                  # E_x and (E_z, E_y) have opposite parity
    if a["wall"] == "magnetic":
        E *= np.where(xs < 0, -1, 1)
    return E


def _far_field(g, a, cs, m):
    """Far field of the mode, from its transverse field in the part of the mesh that does not absorb (farfield.pattern)."""
    free = lambda v: v.real[np.abs(v.imag) < 1e-9 * np.abs(v).max()] / cs.k0
    X, Z = free(cs.x), free(cs.z)
    half = min(X.max(), 1e9 if g.symmetric else -X.min())
    step = g.lam / 3.5 / 12                                                 # a twelfth of the wavelength in the material
    xs = np.linspace(-half, half, 2 * math.ceil(half / step) + 1)
    # levels at the middle of steps that never cross an interface, so the jumps of E_z cost no accuracy
    lev = np.unique(np.round(cs.z[:, 0].real / cs.k0, 6))
    lev = lev[(lev >= Z.min() - 1e-3) & (lev <= Z.max() + 1e-3)]
    parts = [np.linspace(p, q, max(1, math.ceil((q - p) / (step / 2))) + 1) for p, q in zip(lev[:-1], lev[1:])]
    zs, wz = np.concatenate([0.5 * (p[1:] + p[:-1]) for p in parts]), np.concatenate([np.diff(p) for p in parts])
    E = _field(g, a, xs, zs)[:2]
    en = m.energy[:, 1]
    n2 = float(np.sum(cs.eps.real[:, 1] * en) / np.sum(en)) if en.sum() > 0 else m.n_eff.real ** 2
    return farfield.pattern(cs.k0 * xs, cs.k0 * zs, E, m.n_eff.real, n2, wz=cs.k0 * wz)


def _warnings(g, r):
    out = []
    if r["alpha_leakage"] > 0.5:
        out.append(f"The mode loses {r['alpha_leakage']:.3g} cm^-1 by leaking sideways or into the substrate.")
    if r["overlap_idle"] > 0.02 * r["overlap_pumped"] and not float(g.r.get("unpumped_alpha_cm") or 0):
        out.append(f"{100 * r['overlap_idle'] / (r['overlap_idle'] + r['overlap_pumped']):.2g}% of the light in the wells is beyond the ridge's foot, where "
                   "the wells are not pumped. They are taken as lossless; enter their absorption to include it.")
    if r.get("no_threshold"):
        top = max((p[1] for p in r["gain_curve"]), default=None)
        out.append("This mode does not reach threshold. " + ("The carriers push it out of the ridge before there is any gain." if top is None else
                   f"Its net gain peaks at {top:.3g} cm^-1 and it needs {r['modal_gain_needed']:.3g} cm^-1, because the light moves away from the pumped wells or into absorbing ones."))
    if g.spread and "side" not in r:
        out.append("The wells are etched away beside the ridge, so there is no current spreading.")
    a0 = min(r["modes"], key=lambda b: b["g_th"] or math.inf)
    if a0["order"] != r["lateral_mode"] and a0["g_th"]:
        out.append(f"Lateral mode {a0['order']} has a lower threshold gain than the mode shown, so it would lase first.")
    if g.symmetric is False and r["te_fraction"] < 0.9 and r["te_fraction"] > 0.1:
        out.append("The mode is a mixture of TE and TM, because the walls differ.")
    return out
