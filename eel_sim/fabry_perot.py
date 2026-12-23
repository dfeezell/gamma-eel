"""Threshold and efficiency of a Fabry-Perot edge emitter from its transverse mode.

Coldren, Corzine and Masanovic, "Diode Lasers and Photonic Integrated Circuits", 2nd ed., Ch. 2 and 5:

    alpha_m = ln(1/(R1 R2)) / (2 L),   Gamma g_th = alpha_i + alpha_m,   1/tau_p = v_g (alpha_i + alpha_m)
    eta_d = eta_i alpha_m / (alpha_i + alpha_m)
    F1 = (1 - R1) / [(1 - R1) + sqrt(R1/R2) (1 - R2)]        (share of the output leaving facet 1)

Gamma is the modal gain per unit material gain, from the solved mode itself: the change of alpha when a small gain is
put in the active layers. For TE this equals (n_a/n_eff) times the overlap of |E|^2 with the active layers; the plain
overlap (the usual textbook Gamma) is reported next to it. Facet reflectance defaults to the plane-wave value
((n_eff - 1)/(n_eff + 1))^2; the confined mode's own reflectance differs somewhat and is a later step.
"""
from __future__ import annotations

import math

import numpy as np

from . import gain as _gain, materials, slab
from .structure import Structure

C_CM_S = 2.99792458e10


def cavity(alpha_i, gamma, length_um, R1, R2, n_g, eta_i=0.8, wavelength_nm=None):
    """Lumped threshold of a Fabry-Perot laser. alpha_i in cm^-1 (modal); gamma = modal/material gain."""
    if not (0 < R1 <= 1 and 0 < R2 <= 1):
        raise ValueError("Facet reflectances must be between 0 and 1.")
    L = length_um * 1e-4
    am = math.log(1 / (R1 * R2)) / (2 * L)
    tot = alpha_i + am
    vg = C_CM_S / n_g
    p1, p2 = 1 - R1, math.sqrt(R1 / R2) * (1 - R2)
    out = {"alpha_i": alpha_i, "alpha_m": am, "modal_gain_th": tot, "gamma": gamma, "g_th": tot / gamma, "n_g": n_g,
           "tau_p_ps": 1e12 / (vg * tot), "eta_i": eta_i, "eta_d": eta_i * am / tot,
           "F1": p1 / (p1 + p2) if p1 + p2 > 0 else 0.5}
    if wavelength_nm:
        s = 1239.842 / wavelength_nm * out["eta_d"]
        out.update(slope_1_W_per_A=s * out["F1"], slope_2_W_per_A=s * (1 - out["F1"]),
                   mode_spacing_nm=wavelength_nm ** 2 / (2 * n_g * length_um * 1e3))
    return out


def _indices(structure, flat, lam, gain_cm=0.0):
    """Complex indices [top, layers, substrate]. Active layers use the real part of the material model only: their
    absorption and gain are what the gain curve describes, so a model's band-to-band k would count them twice."""
    out = [complex(structure.top.index(lam))]
    for f in flat:
        n = complex(f.layer.index(lam, gain_cm))
        if f.layer.is_active and f.layer.index_mode == "model":
            nm = complex(materials.index(f.layer.material, lam, f.layer.x, f.layer.y))
            n -= 1j * nm.imag * (not f.layer.real_index_only)
        out.append(n)
    out.append(complex(structure.substrate.index(lam)))
    return np.array(out)


def analyze(structure: Structure, dn_g_nm=1.0):
    """Fundamental transverse mode, losses, threshold gain, efficiency and (with a gain curve) current."""
    c = structure.cavity or {}
    pol = c.get("polarization", "TE")
    lam = float(structure.design_wavelength)
    materials.set_temperature(structure.temperature)
    flat = structure.flatten()
    act = np.array([f.layer.is_active for f in flat])
    if not act.any():
        raise ValueError("The structure has no active layers.")
    d = np.array([f.thickness_nm for f in flat])

    def solve(l, g=0.0):
        m = slab.modes(_indices(structure, flat, l, g), d, l, pol)
        if not m:
            raise ValueError(f"The stack does not guide a {pol} mode at {l:g} nm.")
        return m[0]
    m0 = solve(lam)
    g = 10.0
    gamma = (solve(lam, -g).loss_cm(lam) - solve(lam, g).loss_cm(lam)) / (2 * g)
    n1, n2 = solve(lam - dn_g_nm).n_eff.real, solve(lam + dn_g_nm).n_eff.real
    n_g = m0.n_eff.real - lam * (n2 - n1) / (2 * dn_g_nm)
    R0 = ((m0.n_eff.real - 1) / (m0.n_eff.real + 1)) ** 2
    R1, R2 = (R0 if c.get(k) in (None, "") else float(c[k]) for k in ("R1", "R2"))
    eta = float(c.get("eta_i", 0.8))
    Lc, W = float(c.get("length_um", 500.0)), c.get("width_um")
    res = cavity(m0.loss_cm(lam), gamma, Lc, R1, R2, n_g, eta, lam)
    res.update(n_eff=m0.n_eff, leaky=m0.leaky, polarization=pol, overlap_active=float(m0.overlap[1:-1][act].sum()),
               n_wells=int(act.sum()), R1=R1, R2=R2, length_um=Lc, mode=m0)
    ar = structure.active_region or {}
    if ar.get("curve"):
        S, _ = _gain.spectral_factor(ar.get("spectrum"), lam, structure.temperature)
        res["threshold"] = _gain.threshold(res["g_th"] / S, res["n_wells"], float(d[act].mean()), _gain.curve(ar["curve"]),
                                           eta_i=eta, width_um=float(W) if W else None, length_um=Lc,
                                           route=ar.get("route", "J"), abc=ar.get("abc"), polarization=pol)
    return res
