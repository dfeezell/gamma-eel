"""Ridge laser cross-section: geometry, mesh, two-dimensional mode, threshold.

The stack is etched to a flat floor on both sides of a ridge. Each wall has its own angle, measured from the floor inside the
ridge: 90 degrees is vertical, less is wider at the base, more is undercut. An insulator of uniform thickness (measured at
right angles to the surface) covers the floor, the walls and the top, except for a contact opening on top; metal layers of
uniform thickness follow. In the opening they start on the semiconductor, and the outermost metal fills up to the flat top. Settings (structure.ridge):

    enabled, width_um, width_at ("top" | "floor"), etch_nm, angle_left_deg, angle_right_deg (None = same as left),
    insulator {material, x, y, thickness_nm}, opening_um, metals [{material, thickness_nm}] from the semiconductor outward,
    outside (material), unpumped_alpha_cm, cladding_nm

Some designs have a semi-infinite semiconductor on top. A ridge needs a surface, so that medium becomes a layer cladding_nm
thick. The etch depth is measured from the surface; None = 85% of the way to the first well.

The pumped wells are those inside the ridge, or under its foot when the etch stops above them: current spreading is not
calculated. Wells beyond the foot get neither gain nor loss, unless unpumped_alpha_cm gives them an absorption.
"""
from __future__ import annotations

import copy
import math

import numpy as np

from . import fabry_perot, gain as _gain, materials, slab
from .structure import Layer, Structure

DEFAULTS = {"enabled": True, "width_um": 3.0, "width_at": "top", "etch_nm": None, "angle_left_deg": 90.0, "angle_right_deg": None,
            "insulator": {"material": "SiO2", "thickness_nm": 200.0}, "opening_um": None,
            "metals": [{"material": "Ti", "thickness_nm": 20.0}, {"material": "Au", "thickness_nm": 300.0}], "outside": "Air", "unpumped_alpha_cm": 0.0, "cladding_nm": 1500.0}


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
        if r["etch_nm"] in (None, ""):
            r["etch_nm"] = max(round(-0.85 * first, -1), 10.0)
        self.etch = _num(r["etch_nm"], "The etch depth", 0, strict=True)
        if self.etch > self.epi + 1e-6:
            raise ValueError(f"The etch depth ({self.etch:g} nm) is more than the layers' total thickness ({self.epi:.4g} nm).")
        aL = _num(r["angle_left_deg"], "The left wall angle", 30, 135)
        aR = aL if r["angle_right_deg"] in (None, "") else _num(r["angle_right_deg"], "The right wall angle", 30, 135)
        self.angle = (aL, aR)
        self.cot = tuple(0.0 if a == 90 else 1 / math.tan(math.radians(a)) for a in (aL, aR))
        self.sin = tuple(math.sin(math.radians(a)) for a in (aL, aR))
        w = 1000 * _num(r["width_um"], "The ridge width", 0, strict=True)
        self.w_top = w - (self.etch * sum(self.cot) if r["width_at"] == "floor" else 0.0)
        if min(self.w_top, self.w_top + self.etch * sum(self.cot)) < 50:
            raise ValueError("With these wall angles the ridge all but closes to a point. Make it wider, shallower or steeper.")
        ins = r["insulator"] or {}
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

    # ---- walls: x of the surface (film = 0) or of a film face at height z
    def wall(self, side, z, c=0.0):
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
        if z < -self.etch:
            return 0
        up = lambda h: 0 if h <= 0 else int(np.searchsorted(self.c[1:], h)) + 1
        return max(min(lat, up(z + self.etch)), up(z))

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

    # ---- indices
    def indices(self, lam):
        """(semiconductor layers and substrate, films and outside) at a wavelength."""
        semi = fabry_perot._indices(self.s, self.flat, lam)[1:]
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
        out = slab.modes(np.concatenate([[film[-1]], film[1:-1][::-1], semi]),
                         np.concatenate([[f["thickness_nm"] for f in self.films][::-1], left]), self.lam, pol, max_modes=8) if left.sum() > 1 else []
        below = [m.n_eff.real for m in out if m.n_eff.real < n_mode]
        n_out = max(below, default=min(semi[-1].real, n_mode - 0.1))
        self.n_out = n_out                                         # light above this index is held by the ridge
        guess = slab.modes([n_out, n_mode, n_out], [0.5 * (self.w_top + self.floor_width)], self.lam, "TM" if pol == "TE" else "TE")
        n_ridge = guess[0].n_eff.real if guess else n_mode
        q = min([abs(n_ridge ** 2 - m.n_eff.real ** 2) ** 0.5 for m in out], default=1.0)
        return n_ridge, min(max(0.8 * q, 0.02), 0.3)

    def mesh(self, n_mode, q_side=0.17, refine=1.0):
        """Node coordinates, what fills each cell, and each cell's lateral zone. n_mode: roughly the mode's index; q_side: see
        sideways. They set how strongly the absorbing layers must act: a wave leaving at a grazing angle needs more."""
        side_pad = min(max(3.5 / (2 * np.pi * q_side), 3.0), 14.0)                   # wavelengths, about 3.5 decay lengths
        lam, K = self.lam, len(self.films)
        semi, film = self.indices(lam)
        n_max = float(max(semi.real))
        h = lam / n_max / refine                                                    # cubic elements: ample across a guided mode
        hx = min(max(self.w_top / 10 / refine, h), 2 * lam / n_max)
        zf, ctop = -self.etch, self.c[-1]
        n_out = film[-1].real
        # rows
        lev = np.concatenate([self.iface, [zf], self.c, zf + self.c, (self.c[1:-1] - self.c[1]) if self.opening else []])
        lev = np.unique(np.round(lev, 6))
        lev = lev[np.concatenate([[True], np.diff(lev) > 0.02])]
        z = [lev[0]]
        for a, b in zip(lev[:-1], lev[1:]):
            mid = 0.5 * (a + b)
            here = [self.film_index(k, mid) for k in (0, K + 1)] + ([self.in_opening(mid)] if self.opening and 0 < mid < ctop else [])
            if a >= zf and any(self._skin(k, film) for k in here):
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
                     np.linspace(self.c[k], self.c[k + 1], 1 + max(1, math.ceil((self.c[k + 1] - self.c[k]) / h)))[1:]) for k in range(K)]

        def side_lines(side, zz):
            sg = -1 if side == 0 else 1
            x0 = self.wall(side, zz)
            out = [x0 + sg * c / self.sin[side] for _, cc in filmcols for c in cc]
            last = out[-1] if out else x0
            return out + [last + sg * f for f in far]
        lat = [k for k, cc in filmcols for _ in cc] + [K + 1] * len(far)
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
        lat = np.array([0] * ni + lat if self.symmetric else lat[::-1] + [0] * (2 * ni) + lat)
        Z = np.repeat(z[:, None], X.shape[1], 1).astype(complex)
        # what fills each cell: material number and whether its wells are pumped
        zc = 0.5 * (z[1:] + z[:-1])
        layer = np.clip(np.searchsorted(-self.iface, -zc, "right") - 1, 0, len(self.flat))
        fi = np.array([[self.film_index(int(k), v) for k in lat] for v in zc])
        if self.opening:                                                             # the metals (or the outside) fill the contact opening
            xc = np.concatenate([0.5 * (inner[1:] + inner[:-1])] if self.symmetric else [-0.5 * (inner[1:] + inner[:-1])[::-1], 0.5 * (inner[1:] + inner[:-1])])
            i0 = 0 if self.symmetric else len(lat) // 2 - ni
            op = np.zeros(len(lat), bool)
            op[i0:i0 + len(xc)] = np.abs(xc) < fr
            for i in np.flatnonzero((zc > 0) & (zc < (ctop if K > 1 else self.c[1]))):
                fi[i, op] = self.in_opening(zc[i])
        code = np.where(fi == 0, layer[:, None], -fi)                               # >= 0 layer (last = substrate), < 0 film
        # absorbing layers: the coordinate gains an imaginary part that grows as the cube of the depth. A wave with transverse
        # wavenumber q k0 comes back weaker by exp(-2 q f), so f = 7/q leaves less than 1e-6 of its power.
        def stretch(s, q):
            f = min(max(7 / max(q, 1e-3), 12), 150) * lam / (2 * np.pi)
            return np.where(s > 0, (1 + 1j) * f * np.clip(s / lam, 0, 1) ** 3, 0)
        zlo, zhi = z[0] + lam, z[-1] - lam
        q = lambda n: abs(n.real ** 2 - n_mode ** 2) ** 0.5
        Z = Z + stretch(Z.real - zhi, q(film[-1])) - stretch(zlo - Z.real, q(semi[-1]))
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
    act = np.array([f.layer.is_active for f in g.flat] + [False])
    if not act.any():
        raise ValueError("The structure has no active layers.")
    semi, film = g.indices(lam)
    # one-dimensional mode under the ridge: where to look for the two-dimensional ones
    over = [(film[k + 1], f["thickness_nm"]) for k, f in enumerate(g.films) if f["kind"] == "metal" or g.opening < 0.5 * g.w_top][::-1]
    sl = slab.modes(np.concatenate([[film[-1]], [n for n, _ in over], semi]), np.concatenate([[t for _, t in over], g.d]), lam, pol, max_modes=8)
    if not sl:
        raise ValueError(f"The layers under the ridge do not guide a {pol} mode at {lam:g} nm.")
    k1 = len(over) + 1
    share = [float(m.overlap[k1:-1][act[:-1]].sum()) for m in sl]
    n1 = sl[int(np.argmax(share))]
    n_ridge, q_side = g.sideways(n1.n_eff.real, pol, semi, film)
    X, Z, code, lat = g.mesh(n_ridge, q_side, refine)
    wells = (code >= 0) & act[np.maximum(code, 0)]
    foot = np.where(np.add.outer(np.zeros(len(code)), lat) == 0, True, False)
    pumped, idle = wells & foot, wells & ~foot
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
            for m in cs.solve(n_ridge + 1e-5, many):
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


def _result(g, a, modes, code, semi, film, e, pumped, idle, n1, grid, c, pol):
    s, lam, cs, m = g.s, g.lam, a["cs"], a["m"]
    k0 = 2 * np.pi / lam
    total = a["loss_cm"]
    cells = cs.absorbed(m) * k0 * 1e7                                      # cm^-1 from each cell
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
    res = fabry_perot.cavity(total + extra, a["gamma"], L, R1, R2, n_g, float(c.get("eta_i") or 0.8), lam)
    res.update(n_eff=m.n_eff.real, n_eff_imag=m.n_eff.imag, polarization=pol, lateral_mode=a["order"], length_um=L, R1=R1, R2=R2, R_plane_wave=R0,
               width_um=g.pumped_width() / 1000, wavelength=lam, layers=rows, alpha_absorption=absorbed, alpha_leakage=total - absorbed, alpha_extra=extra,
               overlap_pumped=float(en[pumped.ravel()].sum()), overlap_idle=float(en[idle.ravel()].sum()), te_fraction=a["te"],
               slab_n_eff=n1.n_eff.real, unknowns=int(cs.ndof),
               modes=[{"order": b["order"], "n_eff": b["m"].n_eff.real, "loss_cm": b["loss_cm"], "gamma": b["gamma"],
                       "leakage_cm": b["loss_cm"] - float(b["cs"].absorbed(b["m"]).sum()) * k0 * 1e7} for b in modes])
    for b in res["modes"]:
        b["g_th"] = (b["loss_cm"] + extra + res["alpha_m"]) / b["gamma"]
    res["warnings"] = g.notes + _warnings(g, res)
    if (s.active_region or {}).get("curve") and s.active_region.get("enabled", True):
        try:
            res["active_model"] = _gain.report(s, res)
        except (ValueError, OverflowError) as err:
            res["active_model"] = {"error": str(err)}
    # field for the plot
    o = g.outline()
    half = o["half_nm"]
    xs = np.linspace(-half, half, grid[0])
    zs = np.linspace(-g.epi - 0.5 * (o["z_top"] - o["z_bottom"] - g.epi), o["z_top"] + 100, grid[1])
    if g.symmetric:
        E = cs.sample(m, np.abs(xs), zs)
        E[1:, :, xs < 0] *= -1                                              # E_x and (E_z, E_y) have opposite parity
        if a["wall"] == "magnetic":
            E *= np.where(xs < 0, -1, 1)
    else:
        E = cs.sample(m, xs, zs)
    I = np.sum(np.abs(E) ** 2, axis=0)
    return res, {"x": xs, "z": zs, "I": I / I.max(), "E": E}, o


def _warnings(g, r):
    out = []
    if r["alpha_leakage"] > 0.5:
        out.append(f"The mode loses {r['alpha_leakage']:.3g} cm^-1 by leaking sideways or into the substrate.")
    if r["overlap_idle"] > 0.02 * r["overlap_pumped"] and not float(g.r.get("unpumped_alpha_cm") or 0):
        out.append(f"{100 * r['overlap_idle'] / (r['overlap_idle'] + r['overlap_pumped']):.2g}% of the light in the wells is beyond the ridge's foot, where "
                   "the wells are not pumped. They are taken as lossless; enter their absorption to include it.")
    a0 = min(r["modes"], key=lambda b: b["g_th"])
    if a0["order"] != r["lateral_mode"]:
        out.append(f"Lateral mode {a0['order']} has a lower threshold gain than the mode shown, so it would lase first.")
    if g.symmetric is False and r["te_fraction"] < 0.9 and r["te_fraction"] > 0.1:
        out.append("The mode is a mixture of TE and TM, because the walls differ.")
    return out
