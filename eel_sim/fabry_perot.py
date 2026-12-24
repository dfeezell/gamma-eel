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


def analyze(structure: Structure, dn_g_nm=1.0, max_modes=6):
    """One transverse mode of the stack (cavity["mode"], 0 = fundamental): losses by layer, threshold gain,
    efficiency and, with a gain curve, current. cavity["alpha_extra_cm"] is a modal loss added by the user for what the
    layers do not describe (scattering) or to enter a measured internal loss; default 0. cavity["carrier_loss"] adds the absorption by the
    carriers in the wells (gain.well_carriers); off by default."""
    c = structure.cavity or {}
    pol = str(c.get("polarization") or "TE").upper()
    lam = float(structure.design_wavelength)
    materials.set_temperature(structure.temperature)
    flat = structure.flatten()
    act = np.array([f.layer.is_active for f in flat], dtype=bool)
    if not act.any():
        raise ValueError("The structure has no active layers.")
    d = np.array([f.thickness_nm for f in flat])
    n0 = _indices(structure, flat, lam)
    found = slab.modes(n0, d, lam, pol, max_modes=max_modes)
    if not found:
        raise ValueError(f"The stack does not guide a {pol} mode at {lam:g} nm.")
    k = int(c.get("mode") or 0)
    if not 0 <= k < len(found):
        raise ValueError(f"The stack guides {len(found)} {pol} mode(s) at {lam:g} nm; {pol}{k} is not one of them.")
    m0 = found[k]

    def follow(n, l=lam):
        """The same mode after a small change of index or wavelength."""
        return slab.modes(n, d, l, pol, guess=m0.n_eff, points=0)[0]
    g = 10.0
    gamma = (follow(_indices(structure, flat, lam, -g)).loss_cm(lam)
             - follow(_indices(structure, flat, lam, g)).loss_cm(lam)) / (2 * g)

    if not gamma > 1e-9:
        raise ValueError(f"{pol}{k} has no light in the wells, so it cannot lase. Another layer guides it; choose another mode or "
                         "leave that layer out.")

    def group_index(freeze_active):
        ne = []
        for l in (lam - dn_g_nm, lam + dn_g_nm):
            n = _indices(structure, flat, l)
            if freeze_active:
                n[1:-1][act] = n0[1:-1][act]
            ne.append(follow(n, l).n_eff.real)
        return m0.n_eff.real - lam * (ne[1] - ne[0]) / (2 * dn_g_nm)
    n_g, n_g_frozen = group_index(False), group_index(True)

    # modal loss of each stack item: what the loss drops by when that item's own absorption is removed
    total = m0.loss_cm(lam)
    items, order = {}, []
    names = [(structure.top.name, "top")] + [((f.src.name), f.node) for f in flat] + [(structure.substrate.name, "sub")]
    thick = [None] + list(d) + [None]
    for j, (name, key) in enumerate(names):
        if key not in items:
            items[key] = {"name": name, "node": key, "count": 0, "thickness_nm": 0.0, "overlap": 0.0, "idx": []}
            order.append(key)
        it = items[key]
        it["count"] += 1
        it["thickness_nm"] += thick[j] or 0.0
        it["overlap"] += float(m0.overlap[j])
        it["idx"].append(j)
    rows, absorbed = [], 0.0
    for key in order:
        it = items[key]
        idx = it.pop("idx")
        it["alpha_cm"] = 0.0
        if np.any(n0[idx].imag != 0):
            n = n0.copy()
            n[idx] = n[idx].real
            it["alpha_cm"] = total - follow(n).loss_cm(lam)
        absorbed += it["alpha_cm"]
        if it["thickness_nm"] == 0.0:
            it["thickness_nm"] = None
        rows.append(it)

    extra = float(c.get("alpha_extra_cm") or 0.0)
    R0 = ((m0.n_eff.real - 1) / (m0.n_eff.real + 1)) ** 2
    R1, R2 = (R0 if c.get(x) in (None, "") else float(c[x]) for x in ("R1", "R2"))
    eta = float(c.get("eta_i") or 0.8)
    Lc, W = float(c.get("length_um") or 500.0), c.get("width_um")
    if not Lc > 0:
        raise ValueError("The cavity length must be above 0.")
    w, held, N_wells = _gain.well_carriers(structure), 0.0, None
    if w:
        held, N_wells = _gain.carrier_loss(w, gamma, total + extra + math.log(1 / (R1 * R2)) / (2 * Lc * 1e-4))
    res = cavity(total + extra + held, gamma, Lc, R1, R2, n_g, eta, lam)
    res.update(n_eff=m0.n_eff, leaky=m0.leaky, polarization=pol, mode_index=k, overlap_active=float(m0.overlap[1:-1][act].sum()),
               n_wells=int(act.sum()), well_nm=float(d[act].mean()), R1=R1, R2=R2, R_plane_wave=R0, length_um=Lc,
               width_um=float(W) if W not in (None, "") else None, wavelength=lam, mode=m0, n_g_frozen_wells=n_g_frozen,
               alpha_absorption=absorbed, alpha_leakage=total - absorbed if m0.leaky else 0.0, alpha_extra=extra, alpha_carriers=held, N_wells=N_wells, layers=rows,
               modes=[{"polarization": pol, "index": i, "n_eff": m.n_eff.real, "loss_cm": m.loss_cm(lam), "leaky": m.leaky,
                       "overlap_active": float(m.overlap[1:-1][act].sum())} for i, m in enumerate(found)])
    res["warnings"] = _warnings(structure, flat, res) + (_gain.carrier_warnings(w, extra) if w else [])
    ar = structure.active_region or {}
    if ar.get("curve") and ar.get("enabled", True):
        try:
            res["active_model"] = _gain.report(structure, res)
        except (ValueError, OverflowError) as e:
            res["active_model"] = {"error": str(e)}
    return res


_NITRIDE = {"GaN": "GaN (Barker)", "GaN_Miyoshi": "GaN (Miyoshi)", "AlGaN": "AlGaN", "InGaN": "InGaN"}


def _warnings(s, flat, r):
    out = []
    layers = [f.layer for f in flat] + [s.substrate]
    if r["leaky"]:
        out.append("No mode is bound against the outer media: the substrate (or the top medium) has an index above n_eff, so "
                   f"the mode leaks into it and loses {r['alpha_leakage']:.3g} cm^-1. A thicker cladding lowers this loss.")
    used = sorted({L.material for L in layers if L.index_mode == "model" and L.material in _NITRIDE})
    if len(used) > 1 and ("GaN" in used or "GaN_Miyoshi" in used):
        out.append("The nitride layers mix index models that disagree for GaN itself (" + ", ".join(_NITRIDE[u] for u in used)
                   + "), by as much as a cladding's index step. Use AlGaN with x = 0 for GaN, or fixed indices from one source.")
    if r["polarization"] == "TM" and any(str(L.material).startswith(("GaN", "AlGaN", "InGaN", "AlN", "AlInN")) for L in layers):
        out.append("TM modes of nitride layers need the extraordinary index, which the database does not have.")
    if abs(r["n_g"] - r["n_g_frozen_wells"]) > 0.02 * r["n_g_frozen_wells"]:
        out.append(f"The wells are close to or above their model band gap, where the model's dispersion is unreliable: n_g = {r['n_g']:.4g}, "
                   f"but {r['n_g_frozen_wells']:.4g} with the well index held constant. Mode spacing and τ_p depend on it.")
    if any(L.index_mode == "fixed" for L in layers):
        out.append("Layers with a fixed index have no material dispersion, so the group index n_g is too low. Mode spacing and τ_p depend on it.")
    return out
