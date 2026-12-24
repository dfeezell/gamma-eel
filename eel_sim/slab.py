"""Transverse modes of the epitaxial stack: a multilayer slab waveguide with loss, gain or leakage.

The mode travels along y (the laser axis) as exp(i n_eff k0 y - i w t); the layers are stacked along z, top to bottom.
In every layer the transverse field u satisfies u'' + k0^2 (n^2 - n_eff^2) u = 0, with

    TE:  u = E in the plane of the layers;  u and u' continuous
    TM:  u = H in the plane of the layers;  u and u'/n^2 continuous

n is complex (Im n > 0 = loss, the GAMMA-VCSEL convention), so n_eff is complex and the mode's intensity loss is
alpha = 2 k0 Im(n_eff). Outside the stack the field decays, or, when the outer medium's index is above n_eff, travels
outward (a leaky mode, such as a nitride laser on a GaN substrate).

Steps: (1) a finite-difference eigenproblem with real indices gives starting values; (2) the field is carried by exact
transfer matrices from both sides to a matching plane in the highest-index layer, and Newton's method on the
mismatch gives the complex n_eff. The transfer matrices are exact, so the grid of step 1 does not affect the result.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class Mode:
    polarization: str
    n_eff: complex
    leaky: bool            # an outer medium has an index above n_eff
    z: np.ndarray          # nm from the top of the stack
    u: np.ndarray          # complex field (E for TE, H for TM), peak magnitude 1
    n: np.ndarray          # complex index on the same grid
    overlap: np.ndarray    # fraction of the integral of w|u|^2 in each layer (w = 1 for TE, 1/n^2 for TM)
    pieces: list = None    # exact field: (z0, z1, A, B, q, n), u = A exp(iq|z - z0|) + B exp(-iq|z - z0|) from z0 to z1

    def loss_cm(self, wavelength_nm):
        return 4 * np.pi * self.n_eff.imag / wavelength_nm * 1e7


def _q(n, ne, k0):
    """Transverse wavenumber of an outer medium: outgoing if it can carry the wave, decaying otherwise."""
    q = k0 * np.sqrt(n * n - ne * ne + 0j)
    leaky = np.real(n * n) > np.real(ne * ne)
    if leaky:
        return (q if q.real >= 0 else -q), True
    return (q if q.imag >= 0 else -q), False


def _step(u, v, n, d, ne, k0, w, scaled=False):
    """Carry (u, v = w u') through thickness d (nm; negative = upward) of a layer. scaled: leave out the growing
    exponential of an evanescent layer. That moves no root of the mismatch, and without it the mismatch behind a thick
    cladding varies so fast with n_eff that Newton's method finds the root only from very close by."""
    q = k0 * np.sqrt(n * n - ne * ne + 0j)
    if scaled and abs(q.imag) > abs(q.real) and abs(q.imag * d) > 1:
        t = abs(d) * (q if q.imag > 0 else -q)
        e = np.exp(2j * t)
        c, s = 0.5 * (1 + e), np.sign(d) * abs(d) * 0.5 * (e - 1) / (1j * t)
    else:
        c = np.cos(q * d)
        s = np.sin(q * d) / q if abs(q * d) > 1e-9 else d
    return u * c + v / w * s, -w * q * q * s * u + c * v


def _w(n, pol):
    return 1.0 + 0j if pol == "TE" else 1.0 / (n * n)


def _sides(ne, n, d, k0, pol, m, scaled=False):
    """(u, v) at the middle of layer m, from the top and from the bottom outer medium. n includes both outer media."""
    qt, _ = _q(n[0], ne, k0)
    a = (1.0 + 0j, -1j * qt * _w(n[0], pol))               # exp(-i q z) above the stack (outgoing upward)
    for j in range(1, m):
        a = _step(*a, n[j], d[j - 1], ne, k0, _w(n[j], pol), scaled)
    a = _step(*a, n[m], d[m - 1] / 2, ne, k0, _w(n[m], pol), scaled)
    qb, _ = _q(n[-1], ne, k0)
    b = (1.0 + 0j, 1j * qb * _w(n[-1], pol))
    for j in range(len(d), m, -1):
        b = _step(*b, n[j], -d[j - 1], ne, k0, _w(n[j], pol), scaled)
    b = _step(*b, n[m], -d[m - 1] / 2, ne, k0, _w(n[m], pol), scaled)
    return a, b


def _mismatch(ne, n, d, k0, pol, m):
    a, b = _sides(ne, n, d, k0, pol, m, scaled=True)
    sa = np.sqrt(abs(a[0]) ** 2 + abs(a[1] / k0) ** 2)
    sb = np.sqrt(abs(b[0]) ** 2 + abs(b[1] / k0) ** 2)
    return a[0] * b[1] - a[1] * b[0], sa * sb


def _polish(ne, n, d, k0, pol, m, tol=1e-13):
    for _ in range(60):
        h = 1e-7
        f, scale = _mismatch(ne, n, d, k0, pol, m)
        df = (_mismatch(ne + h, n, d, k0, pol, m)[0] - _mismatch(ne - h, n, d, k0, pol, m)[0]) / (2 * h)
        step = -f / df
        if abs(step) > 0.01:
            step *= 0.01 / abs(step)
        ne = ne + step
        if abs(step) < tol:
            break
    f, scale = _mismatch(ne, n, d, k0, pol, m)
    if abs(step) > 1e-9:
        raise ValueError("The mode solver did not converge.")
    return ne


def _guesses(n, d, k0, pol, count):
    """Real-index starting values. If the stack binds no mode between its outer media, an outer medium denser than the
    layer next to it (a cladding on a denser substrate) is replaced by that layer, for the guess only: the mode is
    then leaky and the exact solution finds how much."""
    nr = np.real(n)
    found = _box_modes(nr, d, k0, pol, count)
    if not found:
        alt = nr.copy()
        alt[0], alt[-1] = min(nr[0], nr[1]), min(nr[-1], nr[-2])
        found = _box_modes(alt, d, k0, pol, count) if np.any(alt != nr) else []
    return found


def _box_modes(nr, d, k0, pol, count, cells=900):
    """n_eff of the bound modes from a finite-difference eigenproblem in a box around the stack."""
    top, bot = nr[0], nr[-1]
    pad = 2.0 / k0 / 0.05                                    # room for slowly decaying tails
    pad = min(max(pad, 1.5 * float(np.sum(d))), 6000.0)
    edges = np.concatenate([[-pad, 0.0], np.cumsum(d), [np.sum(d) + pad]])
    eps = np.concatenate([[top], nr[1:-1], [bot]]) ** 2
    f = np.linspace(edges[0], edges[-1], cells + 1)
    h = f[1] - f[0]
    cum = np.concatenate([[0.0], np.cumsum(eps * np.diff(edges))])
    e = np.diff(np.interp(f, edges, cum)) / h                # cell-averaged permittivity
    if pol == "TE":
        A = np.diag(k0 ** 2 * e - 2 / h ** 2) + np.diag(np.full(cells - 1, 1 / h ** 2), 1) \
            + np.diag(np.full(cells - 1, 1 / h ** 2), -1)
    else:                                                     # (e)^(1/2) d/dz (1/e) d/dz (e)^(1/2), symmetric form
        ei = 2.0 / (e[1:] + e[:-1])
        g = np.concatenate([[1 / e[0]], ei, [1 / e[-1]]]) / h ** 2
        off = g[1:-1] * np.sqrt(e[1:] * e[:-1])
        A = np.diag(k0 ** 2 * e - e * (g[1:] + g[:-1])) + np.diag(off, 1) + np.diag(off, -1)
    b2, V = np.linalg.eigh(A)
    zc = 0.5 * (f[1:] + f[:-1])
    inside = (zc > 0) & (zc < np.sum(d))
    out = []
    for i in range(len(b2) - 1, -1, -1):
        if b2[i] <= 0 or np.sqrt(b2[i]) / k0 <= max(top, bot) or len(out) >= count:
            break
        if np.sum(V[inside, i] ** 2) > 0.02:
            out.append(np.sqrt(b2[i]) / k0)
    return out


def _seg(A, B, q, d):
    """Integral over 0..d of |A exp(iqz) + B exp(-iqz)|^2 (exact)."""
    def I(c):
        return d * (1 + c * d / 2) if abs(c * d) < 1e-8 else np.expm1(c * d) / c
    return float((abs(A) ** 2 * I(-2 * q.imag) + abs(B) ** 2 * I(2 * q.imag)
                  + 2 * np.real(A * np.conj(B) * I(2j * q.real))).real)


def modes(indices, thicknesses_nm, wavelength_nm, polarization="TE", max_modes=1, points=1200, guess=None):
    """Modes of the stack, highest n_eff first. indices: complex, [top medium, layers..., substrate];
    thicknesses_nm: the layers only. guess: a known n_eff of nearly the same stack, to follow that one mode
    without the starting eigenproblem."""
    pol = polarization.upper()
    if pol not in ("TE", "TM"):
        raise ValueError("The polarization must be TE or TM.")
    n = np.asarray(indices, dtype=complex)
    d = np.asarray(thicknesses_nm, dtype=float)
    keep = np.concatenate([[True], d > 0, [True]])
    n, dk = n[keep], d[d > 0]
    if len(n) != len(dk) + 2 or not len(dk):
        raise ValueError("Give one index per layer plus the top medium and the substrate.")
    if not np.all(np.isfinite(n)):
        raise ValueError("A layer has no index at this wavelength (its material model is undefined there).")
    k0 = 2 * np.pi / wavelength_nm
    out = []
    for g in ([guess] if guess is not None else _guesses(n, dk, k0, pol, max_modes)):
        m = 1 + int(np.argmax(np.real(n[1:-1])))
        ne = _polish(complex(g), n, dk, k0, pol, m)
        if any(abs(ne - o.n_eff) < 1e-8 for o in out):
            continue
        out.append(_profile(ne, n, dk, d, k0, pol, m, points))
    return out


def _profile(ne, n, dk, d_all, k0, pol, m, points):
    a, b = _sides(ne, n, dk, k0, pol, m)
    # scale the lower solution to the upper one at the matching plane, using the larger of the two components
    r = a[0] / b[0] if abs(b[0]) * k0 > abs(b[1]) else a[1] / b[1]
    L = len(dk)
    tops = [None] * (L + 2)                                   # (u, v) at the top face of each layer
    qt, lt = _q(n[0], ne, k0)
    s = (1.0 + 0j, -1j * qt * _w(n[0], pol))
    for j in range(1, m + 1):
        tops[j] = s
        s = _step(*s, n[j], dk[j - 1], ne, k0, _w(n[j], pol))
    qb, lb = _q(n[-1], ne, k0)
    s = (r, r * 1j * qb * _w(n[-1], pol))
    tops[L + 1] = s
    for j in range(L, m, -1):
        s = _step(*s, n[j], -dk[j - 1], ne, k0, _w(n[j], pol))
        tops[j] = s
    w_int = [1.0 if pol == "TE" else float(np.real(1 / x ** 2)) for x in n]
    I = np.zeros(L + 2)
    z0 = np.concatenate([[0.0], np.cumsum(dk)])
    tail = 1500.0
    zt = np.linspace(-tail, 0, 200, endpoint=False)
    pieces = [] if lt else [(0.0, -np.inf, 1.0, 0.0, qt, n[0])]
    Z, U, N = [zt], [np.exp(-1j * qt * zt)], [np.full(200, n[0])]
    for j in range(1, L + 1):
        q = k0 * np.sqrt(n[j] ** 2 - ne ** 2 + 0j)
        # start from the face farther from the matching plane: the field grows from there, so rounding errors do not
        u, v = tops[j] if j <= m else tops[j + 1]
        up = v / _w(n[j], pol) * (1 if j <= m else -1)
        A, B = 0.5 * (u + up / (1j * q)), 0.5 * (u - up / (1j * q))
        I[j] = w_int[j] * _seg(A, B, q, dk[j - 1])
        zz = np.linspace(0, dk[j - 1], max(int(points * dk[j - 1] / z0[-1]), 6))
        Z.append(z0[j - 1] + zz)
        zf = zz if j <= m else dk[j - 1] - zz
        ends = (z0[j - 1], z0[j])
        pieces.append((*(ends if j <= m else ends[::-1]), A, B, q, n[j]))
        U.append(A * np.exp(1j * q * zf) + B * np.exp(-1j * q * zf))
        N.append(np.full(len(zz), n[j]))
    if not lb:
        pieces.append((z0[-1], np.inf, tops[L + 1][0], 0.0, qb, n[-1]))
    zb = np.linspace(0, tail, 200)
    Z.append(z0[-1] + zb), U.append(tops[L + 1][0] * np.exp(1j * qb * zb)), N.append(np.full(200, n[-1]))
    # the outer tails count only when the field decays there; a leaking field is not normalizable
    I[0] = 0.0 if lt else w_int[0] / (2 * qt.imag)
    I[-1] = 0.0 if lb else w_int[-1] * abs(tops[L + 1][0]) ** 2 / (2 * qb.imag)
    full = np.zeros(len(d_all) + 2)
    full[np.concatenate([[True], d_all > 0, [True]])] = I / I.sum()
    U = np.concatenate(U)
    return Mode(pol, complex(ne), bool(lt or lb), np.concatenate(Z), U / U[np.argmax(np.abs(U))], np.concatenate(N), full, pieces)
