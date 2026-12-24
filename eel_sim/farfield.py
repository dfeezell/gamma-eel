"""Far field of the light that leaves a cleaved facet.

The mode's transverse field E(x, z) just inside the facet is split into plane waves with the transverse wave vector k0 (s_x, s_z). Each one
is matched at the facet: the tangential E and H are continuous, the mode's admittance (H/E, in units of free space) is Y_m, and
the outside wave's is cos(theta) for E perpendicular to the plane of emission (s) and 1/cos(theta) for E in it (p):

    T = 2 Y_m / (Y_m + Y_out) F[E],     Y_m = n_eff for E_x (TE) and <n^2>/n_eff for E_z (TM)

This is the obliquity factor of G. A. Hockham, Electron. Lett. 9, 389 (1973), for TE; it leaves out the light that the facet scatters into
other modes. The angular intensity follows from the plane waves by stationary phase (J. W. Goodman, "Introduction to Fourier Optics", Ch. 3):

    I ~ s_y^2 |E_out|^2,   E_out = (T_x, -(s_x T_x + s_z T_z)/s_y, T_z),   s_y^2 = 1 - s_x^2 - s_z^2

Angles are in air, from the facet normal; positive toward the top of the stack (vertical) and +x (lateral).
"""
from __future__ import annotations

import numpy as np

ANGLES = np.linspace(-90, 90, 721)


def intensity(Fx, Fz, sx, sz, Yx, Yz):
    """Angular intensity (not normalized) from the plane-wave amplitudes of E_x and E_z in the direction (sx, sz)."""
    s2 = sx * sx + sz * sz
    c = np.sqrt(np.clip(1 - s2, 1e-9, None))
    s = np.sqrt(np.where(s2 > 1e-18, s2, 1.0))
    ux, uz = np.where(s2 > 1e-18, sx / s, 0.0), np.where(s2 > 1e-18, sz / s, 1.0)      # along the emission plane
    # (Y_out + Y_m) T = 2 Y_m F, with Y_out = (1/c) p p' + c (1 - p p')
    a, b = 2 * Yx * Fx, 2 * Yz * Fz
    xx, zz, xz = Yx + c + (1 / c - c) * ux * ux, Yz + c + (1 / c - c) * uz * uz, (1 / c - c) * ux * uz
    det = xx * zz - xz * xz
    Tx, Tz = (zz * a - xz * b) / det, (xx * b - xz * a) / det
    return np.where(s2 < 1, c * c * (np.abs(Tx) ** 2 + np.abs(Tz) ** 2) + np.abs(sx * Tx + sz * Tz) ** 2, 0.0)


def widths(theta, I):
    """Peak angle and the outermost full widths at half maximum and at 1/e^2, and the central range with 95% of the cut's power (degrees)."""
    I = np.asarray(I) / np.max(I)

    def outer(level):
        k = np.flatnonzero(I >= level)
        lo, hi = k[0], k[-1]
        a = theta[lo] if lo == 0 else np.interp(level, [I[lo - 1], I[lo]], [theta[lo - 1], theta[lo]])
        b = theta[hi] if hi == len(I) - 1 else np.interp(-level, [-I[hi], -I[hi + 1]], [theta[hi], theta[hi + 1]])
        return float(b - a)
    p = np.concatenate([[0], np.cumsum(0.5 * (I[1:] + I[:-1]) * np.diff(theta))])
    lo, hi = np.interp([0.025 * p[-1], 0.975 * p[-1]], p, theta)
    return {"peak_deg": float(theta[np.argmax(I)]), "fwhm_deg": outer(0.5), "e2_deg": outer(np.exp(-2)), "power95_deg": float(hi - lo)}


def _segment(A, B, q, d, kappa):
    """Integral over 0..d of (A exp(iqz) + B exp(-iqz)) exp(-i kappa z)."""
    def E(c):
        x = c * d
        return d * np.where(np.abs(x) < 1e-6, 1 + x / 2, np.expm1(x) / np.where(np.abs(x) < 1e-6, 1, x))
    return A * E(1j * (q - kappa)) + B * E(-1j * (q + kappa))


def vertical(mode, wavelength_nm, theta=ANGLES):
    """Far field of a transverse mode of the stack (slab.Mode), exact in the field. A leaking outer medium is left out."""
    k0 = 2 * np.pi / wavelength_nm
    s = np.sin(np.radians(theta))
    tm = mode.polarization == "TM"
    F, w0, w1 = np.zeros(len(s), complex), 0.0, 0.0
    for z0, z1, A, B, q, n in mode.pieces:                               # z is a depth, so the upward wave number is -k0 s
        kap, d = -k0 * s, z1 - z0
        if d == np.inf:
            part = A * np.exp(-1j * kap * z0) / (-1j * (q - kap))        # decays downward
        elif d == -np.inf:
            part = A * np.exp(-1j * kap * z0) / (-1j * (q + kap))        # decays upward
        elif d > 0:
            part = np.exp(-1j * kap * z0) * _segment(A, B, q, d, kap)
        else:                                                            # written from the lower face
            part = np.exp(-1j * kap * z0) * _segment(A, B, q, -d, -kap)
        F += part / (n * n if tm else 1)
    if tm:
        keep = np.abs(mode.u / mode.n ** 2) ** 2
        g = np.gradient(mode.z)
        w0, w1 = np.sum(keep * g), np.sum(keep * mode.n.real ** 2 * g)
    ne = mode.n_eff.real
    I = intensity(0 * F, F, 0 * s, s, ne, w1 / w0 / ne) if tm else intensity(F, 0 * F, 0 * s, s, ne, ne)
    return {"theta": theta, "I": I / I.max(), **widths(theta, I)}


def pattern(x, z, E, n_eff, n2, theta=ANGLES, points=46, wz=None):
    """Far field of a two-dimensional mode. x, z: nm times k0; E: (E_x, E_z) on that grid as [z, x]; n2: mean n^2 where E_z is; wz: weights in z.
    Returns a map and the cuts through its highest point."""
    wx, wz = np.gradient(x), np.gradient(z) if wz is None else wz

    def rate(last, before, step):
        """Decay rate of the field at an edge of the grid, from its last two lines; None if it does not decay there."""
        r = np.sum(np.conj(before) * last) / max(np.sum(np.abs(before) ** 2), 1e-300)
        g = -np.log(r) / step if abs(r) > 1e-12 else 0.0
        return g if np.real(g) > 0.02 else None
    E = np.asarray(E)
    gx = rate(E[:, :, 0], E[:, :, 1], x[1] - x[0]), rate(E[:, :, -1], E[:, :, -2], x[-1] - x[-2])
    gz = rate(E[:, 0], E[:, 1], z[1] - z[0]), rate(E[:, -1], E[:, -2], z[-1] - z[-2])

    def waves(p, w, s, g):
        """exp(-i s p) with the weights of the grid. Beyond each edge the field goes on falling at its rate there."""
        P = np.exp(-1j * np.outer(p, s)) * w[:, None]
        for k, sign, c in ((0, -1, g[0]), (-1, 1, g[1])):
            if c is not None:
                P[k] += np.exp(-1j * s * p[k] - (c + 1j * sign * s) * w[k] / 2) / (c + 1j * sign * s)
        return P

    def at(sx, sz):
        """Amplitudes on the grid of directions sz (rows) by sx."""
        px, pz = waves(x, wx, np.asarray(sx, float), gx), waves(z, wz, np.asarray(sz, float), gz).T
        f = [pz @ e @ px for e in E]
        return intensity(f[0], f[1], np.asarray(sx)[None, :], np.asarray(sz)[:, None], n_eff, n2 / n_eff)
    a = np.linspace(-90, 90, 2 * points - 1)
    s = np.sin(np.radians(a))
    M = at(s, s)
    i, j = np.unravel_index(np.argmax(M), M.shape)
    full = np.sin(np.radians(theta))
    for _ in range(3):                                                   # the highest point, on the fine angles
        lat = at(full, [s[i] if _ == 0 else full[i]])[0]
        j = int(np.argmax(lat))
        ver = at([full[j]], full)[:, 0]
        i = int(np.argmax(ver))
    top = max(lat.max(), ver.max())
    return {"theta": theta, "lateral": {"I": lat / lat.max(), "at_deg": float(theta[i]), **widths(theta, lat)},
            "vertical": {"I": ver / ver.max(), "at_deg": float(theta[j]), **widths(theta, ver)},
            "map": {"theta": a, "I": np.minimum(M / top, 1.0)}}
