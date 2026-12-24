"""Waveguide parts for photonic circuits: straight guide, bend, directional coupler and multimode-interference (MMI) splitter.

All of them are solved as cross-sections of the etched stack with the full-vector solver (fem2d.py). The quicker effective index method is not used,
because it can miss the coupling of two rib guides by a factor of four when the etched floor hardly guides light.

Bend: a conformal map turns it into a straight guide [1, Eq. 7.55; 2], and absorbing layers take up the radiated light. The imaginary part of the index
is the bend loss, and the overlap of the bent and the straight mode is what each joint passes on.
Coupler: the even and odd mode of the two guides; the light has crossed completely after lam / 2 / (n_even - n_odd) [1, Sec. 6.4].
MMI: the entering mode is written as a sum of the wide guide's modes, each runs with its own phase, and the sum at the end is projected on the
output guides [3].

Left out: reflections at the joints, the coupling where the guides of a coupler come together, rough walls, tilted walls.

[1] L. A. Coldren, S. W. Corzine, M. L. Masanovic, Diode Lasers and Photonic Integrated Circuits, 2nd ed., Wiley (2012).
[2] M. Heiblum, J. H. Harris, IEEE J. Quantum Electron. 11, 75 (1975).
[3] L. B. Soldano, E. C. M. Pennings, J. Lightwave Technol. 13, 615 (1995).
"""
from __future__ import annotations

import math
from functools import lru_cache

import numpy as np

from . import dbr, fabry_perot, slab
from .fem2d import CrossSection
from .structure import Structure

GUIDE = {"width_um": 1.5, "etch_nm": None, "n_fill": 1.0, "loss_dB_cm": 2.0, "stack": None}
STEP_NM = 450.0                                                            # largest cell of the mesh
STEP = 5.0                                                                 # nm, for the change with wavelength


class Guide:
    """n: indices of the stack (top medium, layers, substrate) at the wavelengths lam (center, below, above); d: thicknesses (nm); etch: depth
    below the top of the stack (nm)."""

    def __init__(self, n, d, etch, width_um, lam, fill=1.0, pol="TE"):
        self.lam = tuple(float(l) for l in lam)
        self.n, self.d = tuple(tuple(float(np.real(v)) for v in q) for q in n), tuple(map(float, d))
        self.etch, self.w, self.fill, self.pol = float(etch), float(width_um) * 1e3, float(fill), pol
        self.key = (self.n, self.d, self.etch, self.w, self.lam, self.fill, pol)

    @classmethod
    def of(cls, s: Structure, o, lam):
        """From the design: o as GUIDE; stack None = the passive layers of the DBR tab, or the stack itself if it has no wells."""
        c = s.cavity or {}
        q = {**dbr.DEFAULTS, **(c.get("dbr") or {})}
        kind = o["stack"] or ("same" if not any(f.layer.is_active for f in s.flatten()) else q["passive"] if q["enabled"] else "etched")
        ps = dbr.passive_stack(s, kind, {**dbr.GUIDE, **(q["guide"] or {})})
        flat = ps.flatten()
        d = [f.thickness_nm for f in flat]
        lams = (lam, lam - STEP, lam + STEP)
        g = cls([fabry_perot._indices(ps, flat, l) for l in lams], d, sum(d) + 500 if o["etch_nm"] in (None, "") else o["etch_nm"], o["width_um"], lams, o["n_fill"],
                str(c.get("polarization") or "TE").upper())
        g.stack = kind
        return g


# ---------------------------------------------------------------- cross-section
def _lines(points, h):
    out = [points[0]]
    for a, b in zip(points, points[1:]):
        k = max(1, math.ceil(abs(b - a) / h - 1e-9))
        out += list(a + (b - a) * np.arange(1, k + 1) / k)
    return out


def _section(key, j, ribs, wall, R=None, deep=False, h=STEP_NM, far=4300.0, gap=None):
    """The cross-section with guides at ribs = [(left, right), ...] in nm. wall "electric" or "magnetic": only the half x > 0, with that wall at
    x = 0; None: all of it. deep: the outer side (x > 0) is etched through all layers. gap: etch depth between two ribs, None = the same."""
    n, d, etch, w, lams, fill, pol = key
    n, lam, total = np.array(n[j]), lams[j], sum(d)
    grow, ends = [0], np.array([1, 2.5, 5, 8.5, 13, 19, 26, 34, 43]) * 100.0
    out = ends * far / 4300.0
    pml = lam * np.arange(1, 6) / 5
    stretch = lambda e, s: e + s * pml * (1 + 1j * pml / lam)
    walls = sorted({v for r in ribs for v in r})
    half = wall is not None
    if half:
        walls = [0.0] + [v for v in walls if v > 1e-9]
    x = np.array(_lines(walls, h), complex)
    x = np.concatenate([x, x[-1] + out])
    x = np.concatenate([x, stretch(x[-1], 1)])
    if not half:
        left = walls[0] - out[:: 1]
        x = np.concatenate([stretch(left[-1], -1)[::-1], left[::-1], x])
    cuts = {0.0, *(-np.cumsum(d))}
    deepest = max(etch, total + 500) if deep else etch
    between = etch if gap is None else gap
    cuts |= {-etch, -deepest, -between}
    z = _lines(sorted(cuts, reverse=True), h)
    down = np.array([3, 6.5, 11, 17, 24, 32]) * 100.0
    z = np.array(z, complex)
    top = z[0] + (np.array([0.5, 1.5, 3, 6, 10]) if n[0] < 1.5 or etch >= 0 and fill >= n[0] else np.array([2, 5, 9, 14, 20])) * 100.0
    z = np.concatenate([z, z[-1] - down])
    z = np.concatenate([stretch(top[-1], 1)[::-1], top[::-1], z, stretch(z[-1], -1)])[::-1]
    xm, zm = (x.real[1:] + x.real[:-1]) / 2, (z.real[1:] + z.real[:-1]) / 2
    lay = np.searchsorted(np.concatenate([[0.0], np.cumsum(d)]), -zm)          # 0 = above, len(d) + 1 = substrate
    col = n[lay]
    inside = np.zeros(len(xm), bool)
    for a, b in ribs:
        inside |= (xm > a) & (xm < b)
    depth = np.where(deep & (xm > max(b for _, b in ribs)), deepest, etch)
    depth = np.where((xm > (0 if half else ribs[0][1])) & (xm < ribs[-1][0]) & (len(ribs) > 1), between, depth)
    idx = np.where(inside[None, :] | (-zm[:, None] > depth[None, :]), col[:, None], fill)
    X, Z = np.meshgrid(x, z)
    return CrossSection(X, Z, np.repeat((idx ** 2 + 0j)[:, :, None], 3, 2), lam, wall or "electric", radius=R)


def _top(key, j=0):
    n, d, *_, lams, fill, pol = key
    m = slab.modes(np.array(n[j]), d, lams[j], pol, points=0)
    if not m or m[0].leaky:
        raise ValueError("The passive layers do not guide light. Choose other passive layers.")
    return m[0].n_eff.real


def _above(key, j):
    """Modes that the substrate and the top medium cannot carry away; the others need not be found exactly."""
    floor = max(key[0][j][-1], key[0][j][0])
    return lambda n: n.real > floor


def _held(cs, modes, key, j, out, loose=False):
    """The modes of the chosen polarization that stay near the ribs (|x| < out), highest index first, with their lateral profile at the height
    of the peak."""
    n, d, etch, w, lams, fill, pol = key
    xc = 0.25 * (cs.x[1:, 1:] + cs.x[1:, :-1] + cs.x[:-1, 1:] + cs.x[:-1, :-1]).real.ravel() / cs.k0
    floor = max(n[j][-1], n[j][0])
    good = []
    for m in modes:
        e = m.energy
        if (e[:, 0].sum() / e.sum() > 0.5) != (pol == "TE"):
            continue
        share = e[np.abs(xc) < out + 700].sum() / e.sum()
        if share < (0.35 if loose else 0.5) or not loose and (m.n_eff.real < floor + 2e-5 or m.n_eff.imag * 4 * math.pi / lams[j] * 1e7 > 5):
            continue
        good.append(m)
    return sorted(good, key=lambda m: -m.n_eff.real)


def _field(cs, m, key, x, z):
    f = cs.sample(m, x, z)[0 if key[-1] == "TE" else 1]
    f = f * np.exp(-1j * np.angle(f.ravel()[np.argmax(np.abs(f))]))
    return f


def _zgrid(key):
    return np.linspace(-sum(key[1]) - 600, 300, 41)


@lru_cache(maxsize=48)
def _straight(key):
    """(n_eff at the three wavelengths, does a second lateral mode exist)."""
    w = key[3]
    even = "electric" if key[-1] == "TE" else "magnetic"                   # E_x is even in x between electric walls
    r = []
    for j in range(3):
        cs = _section(key, j, [(-w / 2, w / 2)], even)
        m = _held(cs, cs.solve(_top(key, j), 5, need=_above(key, j)), key, j, w / 2)
        if not m:
            raise ValueError("The waveguide does not hold a mode. Make it wider or etch deeper.")
        r.append(m[0].n_eff.real)
    cs = _section(key, 0, [(-w / 2, w / 2)], "magnetic" if key[-1] == "TE" else "electric")
    return tuple(r), bool(_held(cs, cs.solve(r[0], 5, need=_above(key, 0)), key, 0, w / 2))


def _poly(r, step=STEP):
    return float(r[0]), float((r[2] - r[1]) / (2 * step)), float((r[2] + r[1] - 2 * r[0]) / (2 * step ** 2))


def at(c, dlam):
    return c[0] + c[1] * dlam + c[2] * dlam ** 2


def straight(g: Guide):
    """{"n": (n_eff, slope, curvature) over the wavelength in nm, "ng", "multimode"}."""
    r, second = _straight(g.key)
    c = _poly(r)
    return {"n": c, "ng": c[0] - g.lam[0] * c[1], "multimode": second}


@lru_cache(maxsize=64)
def _bend(key, R, deep):
    w = key[3]
    n0 = _straight(key)[0]
    cs = _section(key, 0, [(-w / 2, w / 2)], None, R * 1e3, deep)
    ref = _section(key, 0, [(-w / 2, w / 2)], None)
    a = _held(ref, ref.solve(n0[0], 4, need=_above(key, 0)), key, 0, w / 2)[0]
    x, z = np.linspace(-w / 2 - 1500, w / 2 + 1500, 121), _zgrid(key)
    f0 = _field(ref, a, key, x, z)
    best = None
    for guess in (n0[0], n0[0] * (1 + 0.35 * w / 2e3 / R)):                 # the mode moves outward, where the way is longer
        for m in _held(cs, cs.solve(guess, 8, need=lambda n: (n.real > n0[0] - 0.01) & (n.imag < 0.005)), key, 0, w / 2, loose=True):
            f = _field(cs, m, key, x, z)
            q = abs(np.vdot(f0, f)) ** 2 / (np.vdot(f0, f0).real * np.vdot(f, f).real)
            if best is None or q > best[0]:
                best = (q, m.n_eff)
        if best and best[0] > 0.8:
            break
    if not best or best[0] < 0.4:
        raise ValueError(f"A bend with a radius of {R:g} µm does not hold the light. Use a larger radius or etch deeper.")
    return best[1].real - n0[0], max(0.0, 4 * math.pi / key[4][0] * best[1].imag * 1e3), float(min(1.0, best[0]))


def bend(g: Guide, R, deep=False):
    """{"n": coefficients of n_eff on the center line, "alpha_um": power lost by radiation per um, "joint": power that each joint with a
    straight guide passes on}. deep: the outer side is etched through all layers."""
    if R * 1e3 < 3 * g.w:
        raise ValueError("The bend radius must be at least three times the width of the waveguide.")
    dn, a, q = _bend(g.key, float(R), bool(deep))
    c = straight(g)["n"]
    return {"n": (c[0] + dn, c[1], c[2]), "alpha_um": a, "joint": q}


@lru_cache(maxsize=48)
def _pair(key, gap, depth):
    w, e = key[3], gap * 500.0
    n0 = _straight(key)[0]
    out = []
    for j in (0, 2):
        r = []
        for wall in (("electric", "magnetic") if key[-1] == "TE" else ("magnetic", "electric")):
            cs = _section(key, j, [(-e - w, -e), (e, e + w)], wall, gap=depth)
            m = _held(cs, cs.solve(n0[j] + 1e-3, 6, need=_above(key, j)), key, j, e + w)
            if not m:
                raise ValueError("The two waveguides of the coupler do not hold separate modes. Widen the gap.")
            r.append(m[0].n_eff.real - n0[j])
        out.append(r)
    return out


def coupler(g: Guide, gap, depth=None):
    """Even and odd mode of two guides: {"even", "odd": coefficients of n_eff, "cross_um": length for a complete crossing}. gap in um; depth: etch depth in the
    gap (nm), None = as beside the guides."""
    if gap <= 0.05:
        raise ValueError("The gap of the coupler must be wider than 0.05 µm.")
    p, c = _pair(g.key, float(gap), None if depth in (None, "") else float(depth)), straight(g)["n"]
    e, o = ((c[0] + p[0][k], c[1] + (p[1][k] - p[0][k]) / STEP, c[2]) for k in (0, 1))
    return {"even": e, "odd": o, "cross_um": g.lam[0] * 1e-3 / 2 / (e[0] - o[0])}


@lru_cache(maxsize=32)
def _wide(key, W, both):
    """Modes of the wide guide: n_eff minus that of the access guide at two wavelengths, and the fields on a grid."""
    n0, w = _straight(key)[0], key[3]
    x, z = np.linspace(-W / 2 - 1500, W / 2 + 1500, int(W / 60) + 51), _zgrid(key)
    rows = []
    first = "electric" if key[-1] == "TE" else "magnetic"
    for wall in ("electric", "magnetic"):
        if not both and wall != first:                                    # light from the middle never enters the odd modes
            continue
        got = []
        for j in (0, 2):
            cs = _section(key, j, [(-W / 2, W / 2)], wall, h=400.0)
            m = _held(cs, cs.solve(_top(key, j), 6 + int(W / 1000), most=260, need=_above(key, j)), key, j, W / 2)
            got.append((cs, m))
        for a, b in zip(got[0][1], got[1][1]):
            f = _field(got[0][0], a, key, x[x >= 0], z).real
            even = (wall == "electric") == (key[-1] == "TE")
            f = np.concatenate([(1 if even else -1) * f[:, ::-1][:, : np.count_nonzero(x < 0)], f], 1)
            rows.append((a.n_eff.real - n0[0], b.n_eff.real - n0[2], f / math.sqrt(np.sum(f * f))))
    rows.sort(key=lambda r: -r[0])
    cs = _section(key, 0, [(-w / 2, w / 2)], "electric" if key[-1] == "TE" else "magnetic")
    m = _held(cs, cs.solve(n0[0], 5, need=_above(key, 0)), key, 0, w / 2)[0]
    xf = np.linspace(0, w / 2 + 2500, 200)
    return rows, x, z, xf, _field(cs, m, key, xf, z).real


def mmi(g: Guide, W, inputs, outputs):
    """{"n": coefficients of every mode, "a", "b": overlap of each input and output guide (centers in um) with them, "beat_um"}.
    Field transmission = b diag(phase) a^T."""
    if any(abs(c) + g.w / 2e3 > W / 2 + 1e-6 for c in (*inputs, *outputs)):
        raise ValueError("The waveguides at the ends of the MMI section must fit inside its width.")
    rows, x, z, xf, f = _wide(g.key, W * 1e3, any(abs(c) > 1e-6 for c in inputs))
    if len(rows) < 2:
        raise ValueError("The MMI section holds too few modes. Make it wider.")
    c = straight(g)["n"]

    def ends(centers):
        out = []
        for q in centers:
            e = np.stack([np.interp(np.abs(x - q * 1e3), xf, r, right=0) for r in f])
            e /= math.sqrt(np.sum(e * e))
            out.append([np.sum(e * r[2]) for r in rows])
        return np.array(out)
    n = [(c[0] + r[0], c[1] + (r[1] - r[0]) / STEP, c[2]) for r in rows]
    return {"n": n, "a": ends(inputs), "b": ends(outputs), "beat_um": g.lam[0] * 1e-3 / 2 / (n[0][0] - n[1][0]) / (1 if any(abs(c) > 1e-6 for c in inputs) else 3 / 8)}


def mmi_length(g: Guide, m):
    """The shortest length (um) that splits the light of the first input in two with nearly the least loss."""
    n = np.array([c[0] for c in m["n"]])
    two = len(m["a"]) > 1
    L = np.linspace(0.3 if two else 0.15, 1.6 if two else 0.45, 6001) * m["beat_um"]
    P = np.abs(np.exp(2j * math.pi / (g.lam[0] * 1e-3) * np.outer(L, n)) @ (m["b"] * m["a"][0]).T) ** 2
    s = P.min(1)
    k = int(np.argmax(s >= 0.95 * s.max()))
    while k + 1 < len(s) and s[k + 1] > s[k]:
        k += 1
    return float(L[k])
