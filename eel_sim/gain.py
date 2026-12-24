"""Optional gain model: threshold current density/current and first-order modulation estimates.

Carried over from GAMMA-VCSEL (vcsel_sim/gain.py at commit 4796410) without its two VCSEL-only functions
(standing-wave well roll-off and the report built on the vertical-cavity analysis).

Everything here is a post-processing step on a finished threshold analysis, which gives the threshold material
gain g_th of the active layers (all wells equal), the confinement factor Gamma and the photon lifetime tau_p. A gain curve for ONE quantum well then converts g_th into carrier
density and current density.

Gain curves follow Coldren, Corzine & Masanovic, "Diode Lasers and Photonic Integrated Circuits", 2nd ed.
(Wiley 2012), Sec. 4.6, Tables 4.4 (gain vs carrier density) and 4.5 (gain vs current density):

    g(N) = g0N ln[(N + Ns)/(Ntr + Ns)]        N = (Ntr + Ns) exp(g/g0N) - Ns        dg/dN = g0N/(N + Ns)
    g(J) = g0J ln[(J + Js)/(Jtr + Js)]        J = (Jtr + Js) exp(g/g0J) - Js

The three-parameter fit is used where the book gives one; otherwise the two-parameter fit (Ns = 0 or Js = 0).
With Nw identical, equally pumped wells each well needs g_th and carries J_w. Following Coldren, J = eta_i I / A is
the current density reaching the active region, so J_th = Nw J_w and I_th = J_th A / eta_i.

Small-signal modulation follows Coldren Ch. 5 (Eqs. 5.51-5.53 and Fig. 5.4), with the photon density from the
above-threshold steady state, Np = eta_i (I - I_th)/(q v_g g_th V), and gain compression a = a0/(1 + eps Np):

    w_R^2 = v_g a Np / tau_p,     K = 4 pi^2 (tau_p + eps/(v_g a0)),     gamma = K f_R^2 + gamma_0
    w_P^2 = w_R^2 [1 - (gamma/w_R)^2 / 2],    w_3dB^2 = w_P^2 + sqrt(w_P^4 + w_R^4)

v_g is taken as 1/(Gamma g_th tau_p), the group velocity that makes the solver's own rate identity exact.
These are intrinsic, first-order numbers: no self-heating, transport, parasitics or spatial hole burning.
"""
import math

Q = 1.602176634e-19          # C

REF_COLDREN = ("L. A. Coldren, S. W. Corzine, M. L. Masanovic, Diode Lasers and Photonic Integrated Circuits, "
               "2nd ed., Wiley (2012), Sec. 4.6, Tables 4.4 and 4.5")

# Units: N in 1e18 cm^-3, J in A/cm^2, g0 in cm^-1. Each fit is (Ntr, Ns, g0) / (Jtr, Js, g0); Ns/Js = 0 for a
# two-parameter fit. "J" is the fit used by default, "J_alt" an alternative (radiative current only).
LIBRARY = {
    "ingaas_gaas_80A": dict(
        label="In0.2Ga0.8As/GaAs 80 Å QW (≈980 nm)", system="GaAs", well_nm=8.0, wavelength_nm=980,
        N=(1.8, -0.4, 1800), N2=(1.8, 2100),
        J=(50, -10, 1100), J_kind="radiative + barrier + Auger (C = 3.5e-30 cm^6/s, 100 Å barriers)",
        J_alt=(50, 0, 1440), J_alt_kind="radiative only",
        ref=REF_COLDREN, note="Coldren Table 5.1 uses this well for its worked VCSEL example."),
    "gaas_algaas_80A": dict(
        label="GaAs/Al0.2Ga0.8As 80 Å QW (≈850 nm)", system="GaAs", well_nm=8.0, wavelength_nm=850,
        N=(2.6, 1.1, 3000), N2=(2.6, 2400),
        J=(110, 50, 1600), J_kind="radiative + barrier + Auger (C = 3.5e-30 cm^6/s, 100 Å barriers)",
        J_alt=(105, 70, 2000), J_alt_kind="radiative only",
        ref=REF_COLDREN, note=""),
    "gaasp_140A_tm": dict(
        label="GaAsP/AlGaAs 140 Å QW, −0.57% tensile, TM gain (≈808 nm, GaAs)", system="GaAs", well_nm=14.0, wavelength_nm=808,
        N=None, N2=None,
        J=(130, 0, 1240), J_kind="measured fit (two-parameter)",
        ref="A. Knauer et al., Semicond. Sci. Technol. 20, 621 (2005), structure D", tm=True,
        note="TM gain. Measured on 100 µm broad-area lasers. The transparency current density is the paper's 148 A/cm² at the contact times "
             "its internal efficiency of 0.88. The material gain is the measured modal gain divided by this tool's confinement of 0.0107. "
             "No carrier-density fit, so no differential gain or modulation estimate."),
    "ingaas_gaas_60A": dict(
        label="In0.34Ga0.66As/GaAs 60 Å QW, strained (≈1150 nm, GaAs)", system="GaAs", well_nm=6.0, wavelength_nm=1150,
        N=None, N2=None,
        J=(48, 0, 1550), J_kind="measured fit (two-parameter)",
        ref="G. Erbert et al., IEEE J. Sel. Topics Quantum Electron. 11, 1217 (2005), structure D",
        note="Measured on broad-area lasers with two wells. The transparency current density per well is half the paper's 110 A/cm² at the "
             "contact times its internal efficiency of 0.88. The material gain is the measured modal gain divided by this tool's "
             "confinement of 0.0071. No carrier-density fit, so no differential gain or modulation estimate."),
    "gaas_bulk": dict(
        label="Bulk GaAs (current per area for 80 Å)", system="GaAs", well_nm=8.0, wavelength_nm=870,
        N=(1.85, 6, 4200), N2=(1.85, 1500),
        J=(80, 140, 1400), J_kind="radiative + barrier + Auger (C = 3.5e-30 cm^6/s, 100 Å barriers)",
        J_alt=(75, 200, 1800), J_alt_kind="radiative only",
        ref=REF_COLDREN, note="Bulk active region; the current fit assumes an 80 Å thickness."),
    "ingaas_inp_30A_c1": dict(
        label="InGaAs 30 Å QW, +1% compressive (≈1550 nm, InP)", system="InP", well_nm=3.0, wavelength_nm=1550,
        N=(3.3, -0.8, 3400), N2=(3.3, 4000),
        J=(13, 2, 2800), J_kind="radiative only (add Auger with the N route and C)",
        ref=REF_COLDREN, note="Q1.08 barriers."),
    "ingaas_inp_60A_0": dict(
        label="InGaAs 60 Å QW, unstrained (≈1550 nm, InP)", system="InP", well_nm=6.0, wavelength_nm=1550,
        N=(2.2, 1.3, 2400), N2=(2.2, 1800),
        J=(17, 11, 1500), J_kind="radiative only (add Auger with the N route and C)",
        ref=REF_COLDREN, note="Q1.08 barriers."),
    "ingaas_inp_120A_t037": dict(
        label="InGaAs 120 Å QW, −0.37% tensile, TM gain (≈1550 nm, InP)", system="InP", well_nm=12.0, wavelength_nm=1550,
        N=(1.85, 0.6, 2100), N2=(1.85, 1800),
        J=(32, 18, 1400), J_kind="radiative only (add Auger with the N route and C)",
        ref=REF_COLDREN, tm=True,
        note="TM gain: light polarized normal to the well. Use it with the waveguide's TM mode."),
    "ingaas_inp_150A_t1": dict(
        label="InGaAs 150 Å QW, −1% tensile, TM gain (≈1550 nm, InP)", system="InP", well_nm=15.0, wavelength_nm=1550,
        N=(1.7, 0.6, 2900), N2=(1.7, 2300),
        J=(35, 10, 1700), J_kind="radiative only (add Auger with the N route and C)",
        ref=REF_COLDREN, tm=True,
        note="TM gain: light polarized normal to the well. Use it with the waveguide's TM mode."),
    "ingaas_bulk_inp": dict(
        label="Bulk In0.53Ga0.47As (current per area for 60 Å)", system="InP", well_nm=6.0, wavelength_nm=1650,
        N=(1.1, 5, 3000), N2=(1.1, 1000),
        J=(11, 30, 1000), J_kind="radiative only (add Auger with the N route and C)",
        ref=REF_COLDREN, note="Bulk active region; the current fit assumes a 60 Å thickness."),
    "ingaasp_65A": dict(
        label="InGaAsP/InGaAsP 65 Å QW (≈1550 nm, InP)", system="InP", well_nm=6.5, wavelength_nm=1550,
        N=None, N2=None,
        J=(44, 0, 1040), J_kind="measured fit (two-parameter)",
        ref=REF_COLDREN + "; data from J. W. Raring, PhD dissertation, UC Santa Barbara (2006)",
        note="No carrier-density fit, so no differential gain or modulation estimate."),
    "ingaasp_70A": dict(
        label="InGaAsP/InGaAsP 70 Å QW, +1% compressive (≈1550 nm, InP)", system="InP", well_nm=7.0, wavelength_nm=1550,
        N=None, N2=None,
        J=(43, 0, 1140), J_kind="measured fit (two-parameter)",
        ref="J. W. Raring, E. J. Skogen, S. P. DenBaars, L. A. Coldren, J. Crystal Growth 273, 26 (2004), ten centered wells",
        note="Measured on 50 µm broad-area lasers. The material gain is the measured modal gain divided by the authors' confinement of "
             "0.123. No carrier-density fit, so no differential gain or modulation estimate."),
    "ingaas_inalgaas_10A_sl": dict(
        label="In0.74Ga0.26As/InAlGaAs superlattice, 10 Å layers (≈1310 nm, InP)", system="InP", well_nm=1.0, wavelength_nm=1310,
        N=None, N2=None,
        J=(21.7, 0, 1950), J_kind="measured fit (two-parameter)",
        ref="A. Babichev et al., arXiv:2408.02469 (2024), structure 2",
        note="Measured on 100 µm broad-area lasers with 23 periods. The current density is per InGaAs layer. The material gain is the measured "
             "modal gain divided by this tool's confinement of 0.0235. The layers are coupled, so the curve holds only for this "
             "superlattice. No carrier-density fit, so no differential gain or modulation estimate."),
    "ingan_80A_farrell": dict(
        label="In0.10Ga0.90N 80 Å QW, m-plane (≈412 nm, GaN)", system="GaN", well_nm=8.0, wavelength_nm=412,
        N=None, N2=None,
        J=(200, 7033, 5400), J_kind="measured on ridge lasers (three-parameter)",
        ref="R. M. Farrell, D. A. Haeger, P. S. Hsu, K. Fujito, D. F. Feezell, S. P. DenBaars, J. S. Speck, S. Nakamura, "
            "Appl. Phys. Lett. 99, 171115 (2011)",
        note="The paper's fit (600 A/cm², 21.1 kA/cm², 5400 cm⁻¹) is for the current reaching three wells together; it is divided by three "
             "here. The material gain is the measured modal gain divided by the authors' confinement of 0.087. No carrier-density fit, so "
             "no differential gain with carriers or modulation estimate."),
    "ingan_25A_farrell": dict(
        label="m-plane InGaN as printed in Coldren Table 4.5 (use the 80 Å entry)", system="GaN", well_nm=2.5, wavelength_nm=405,
        N=None, N2=(8.0, 2400),
        J=(900, 31000, 5403), J_kind="measured on ridge lasers (three-parameter)",
        ref=REF_COLDREN + "; current fit from R. M. Farrell, D. F. Feezell et al., m-plane InGaN/GaN laser diodes",
        note="Kept so that older files open. The book lists this fit as one 25 Å well, before the paper was published. The published lasers have "
             "three 80 Å wells and the published fit is 600 A/cm² and 21.1 kA/cm² for all three, so this entry gives a threshold several times too "
             "high. Use the 80 Å entry instead."),
    "ingan_25A_ryu": dict(
        label="In0.15Ga0.85N 25 Å QW, c-plane (≈445 nm)", system="GaN", well_nm=2.5, wavelength_nm=445,
        N=None, N2=(8.0, 2400),
        J=(267, 0, 1200), J_kind="measured on ridge lasers (two-parameter)",
        ref=REF_COLDREN + "; current fit from H. Y. Ryu et al., Appl. Phys. Lett. 93, 011105 (2008)",
        note="Fit to one-well, 445 nm ridge lasers. The paper gives a transparency current density of 300 A/cm² at the contact; "
             "it is multiplied here by the paper's injection efficiency, 0.89, to give the current reaching the well. The material gain "
             "rests on the authors' calculated confinement factor of 0.007. With two or more c-plane wells, holes can crowd into the p-side well, so treating "
             "the wells as identical can put the threshold well below the measured one. Carrier-density fit two-parameter only."),
}


def catalog():
    out = []
    for k, e in LIBRARY.items():
        out.append({"key": k, **{kk: e.get(kk) for kk in ("label", "system", "well_nm", "wavelength_nm", "ref", "note",
                                                       "J_kind", "J_alt_kind")},
                    "tm": bool(e.get("tm")), "N": e.get("N") or e.get("N2"), "J": e.get("J"), "J_alt": e.get("J_alt"),
                    "N_three": bool(e.get("N"))})
    return out


def _fit(t):
    """(Xtr, Xs, g0) or (Xtr, g0) -> (Xtr, Xs, g0)."""
    if t is None:
        return None
    t = tuple(float(v) for v in t)
    return t if len(t) == 3 else (t[0], 0.0, t[1])


def curve(spec):
    """Resolve a gain-curve spec into fits. spec: {"key": library key, "current": "J" | "J_alt"} or
    {"custom": {"N": [Ntr, Ns, g0N] | null, "J": [Jtr, Js, g0J] | null, "well_nm": .., "label": ..}}."""
    if spec.get("custom"):
        c = spec["custom"]
        N, J = _fit(c.get("N")), _fit(c.get("J"))
        if not N and not J:
            raise ValueError("A custom gain curve needs a carrier-density fit, a current-density fit, or both.")
        return {"label": c.get("label") or "Custom gain curve", "N": N, "J": J, "well_nm": c.get("well_nm"),
                "ref": c.get("ref") or "user defined", "tm": False, "J_kind": c.get("J_kind") or "user defined"}
    e = LIBRARY.get(spec.get("key"))
    if not e:
        raise ValueError(f"Unknown gain curve {spec.get('key')!r}.")
    alt = spec.get("current") == "J_alt" and e.get("J_alt")
    return {"label": e["label"], "N": _fit(e.get("N") or e.get("N2")), "J": _fit(e["J_alt"] if alt else e["J"]),
            "well_nm": e["well_nm"], "ref": e["ref"], "tm": bool(e.get("tm")),
            "J_kind": e["J_alt_kind"] if alt else e["J_kind"], "N_three": bool(e.get("N"))}


def x_of_g(fit, g):
    """Invert g = g0 ln[(X + Xs)/(Xtr + Xs)]."""
    Xtr, Xs, g0 = fit
    return (Xtr + Xs) * math.exp(g / g0) - Xs


def g_of_x(fit, X):
    Xtr, Xs, g0 = fit
    return g0 * math.log((X + Xs) / (Xtr + Xs))


def threshold(g_th, n_wells, well_nm, cv, eta_i=0.8, width_um=None, length_um=None, area_um2=None,
              route="J", abc=None, polarization="TE", side=None):
    """Threshold carrier density, current density and current for n_wells identical wells needing g_th each.

    route "J": J_th = Nw * J_w(g_th) from the current fit.
    route "N": N_th from the carrier fit, J_th = q Nw d (A N + B N^2 + C N^3) with abc = (A, B, C) in
               s^-1, cm^3/s, cm^6/s.
    J is Coldren's eta_i I / A (current reaching the wells); I_th = J_th A / eta_i.
    side = (width_um, share): wells beside the stripe, width_um in all, that get enough current for share * g_th. Their
    current is added to I_th, and J_th_terminal = I_th / A then includes it; J_th and J_w stay those under the stripe."""
    if not (0 < eta_i <= 1):
        raise ValueError("The injection efficiency η_i must be between 0 and 1.")
    out = {"label": cv["label"], "ref": cv["ref"], "route": route, "eta_i": eta_i, "n_wells": int(n_wells),
           "well_nm": well_nm, "g_th": g_th, "warnings": []}
    if bool(cv.get("tm")) != (str(polarization).upper() == "TM"):
        out["warnings"].append(f"This curve is {'TM' if cv.get('tm') else 'TE'} gain but the mode is {str(polarization).upper()}.")
    if cv.get("well_nm") and well_nm and abs(well_nm - cv["well_nm"]) > 0.1 * cv["well_nm"]:
        out["warnings"].append(f"The design's wells are {well_nm:.3g} nm thick but the curve is for {cv['well_nm']:.3g} nm wells.")
    if g_th <= 0:
        out["warnings"].append("g_th ≤ 0: the wells are at or below transparency.")
    N = cv.get("N")
    if N:
        Nth = x_of_g(N, g_th) * 1e18                            # cm^-3
        out["N_th"] = Nth
        out["a"] = N[2] / ((Nth / 1e18 + N[1]) * 1e18)          # dg/dN, cm^2
        out["N_tr"] = N[0] * 1e18
    if route == "N":
        if not N:
            raise ValueError("This gain curve has no carrier-density fit, so the N route is not available.")
        A, B, C = (abc or (0.0, 0.0, 0.0))
        out["abc"] = [A, B, C]
        if not (A > 0 or B > 0 or C > 0):
            # without recombination coefficients N_th cannot be turned into a current: report N only
            out["warnings"].append("The g(N) route needs the recombination coefficients A, B and C to turn N_th "
                                   "into current; enter them (or use the g(J) route).")
            out["needs_abc"] = True
            return out
        d = well_nm * 1e-7
        Jw = Q * d * (A * Nth + B * Nth ** 2 + C * Nth ** 3)
        Jtr_w = Q * d * (A * N[0] * 1e18 + B * (N[0] * 1e18) ** 2 + C * (N[0] * 1e18) ** 3)
        out["abc"] = [A, B, C]
    else:
        J = cv.get("J")
        if not J:
            raise ValueError("This gain curve has no current-density fit; use the N route with A, B, C.")
        Jw, Jtr_w = x_of_g(J, g_th), J[0]
        out["dg_dJ"] = J[2] / (Jw + J[1])                       # per-well, cm^-1 / (A/cm^2)
        out["J_kind"] = cv.get("J_kind")
    # Coldren's convention: J = eta_i I / A is the current density that reaches the active region, so
    # J_th = Nw J_w and I_th = J_th A / eta_i; the terminal current density I/A is reported separately
    out["J_w"] = Jw
    out["J_tr"] = n_wells * Jtr_w
    out["J_th"] = n_wells * Jw
    out["J_th_terminal"] = out["J_th"] / eta_i
    if area_um2 is None and width_um and length_um:
        area_um2 = width_um * length_um                     # stripe width x cavity length
    if area_um2:
        out["area_um2"] = area_um2
        out["I_tr_mA"] = out["J_tr"] * area_um2 * 1e-8 * 1e3 / eta_i
        out["I_th_mA"] = out["J_th"] * area_um2 * 1e-8 * 1e3 / eta_i
        out["V_active_cm3"] = n_wells * well_nm * 1e-7 * area_um2 * 1e-8
        if side and side[0] and width_um:
            Js = n_wells * well_current_function(cv, route, well_nm, out.get("abc") or (0, 0, 0))(side[1] * g_th)
            out["J_side"] = Js
            out["I_side_mA"] = Js * area_um2 * side[0] / width_um * 1e-8 * 1e3 / eta_i
            out["I_th_mA"] += out["I_side_mA"]
            out["J_th_terminal"] = out["I_th_mA"] * 1e-3 / (area_um2 * 1e-8)
    return out


def modulation(th, gamma, tau_p_ps, g_th, I_mA, eps=1.5e-17, gamma0=0.0):
    """First-order intrinsic small-signal response at bias I (Coldren Ch. 5). th = threshold() result with
    N_th, a, I_th_mA and V_active_cm3. Returns f_R, gamma, K, f_3dB (GHz / ns) and D (GHz/sqrt(mA))."""
    if "a" not in th or "I_th_mA" not in th:
        raise ValueError("The modulation estimate needs a carrier-density gain fit and a stripe width and length.")
    tau_p = tau_p_ps * 1e-12
    vg = 1.0 / (gamma * g_th * tau_p)                          # cm/s
    a0, V, eta = th["a"], th["V_active_cm3"], th["eta_i"]
    Ith = th["I_th_mA"]
    K = 4 * math.pi ** 2 * (tau_p + eps / (vg * a0))           # s
    D = math.sqrt(eta * gamma * vg * a0 / (Q * V)) / (2 * math.pi) * math.sqrt(1e-3)   # Hz per sqrt(mA), eps = 0
    out = {"v_g": vg, "K_ns": K * 1e9, "D_GHz_per_sqrt_mA": D * 1e-9, "eps": eps, "gamma0_per_ns": gamma0 * 1e-9,
           "f3dB_max_GHz": 2 * math.sqrt(2) * math.pi / K * 1e-9, "I_mA": I_mA}
    if I_mA is None or I_mA <= Ith:
        return out
    Np = eta * (I_mA - Ith) * 1e-3 / (Q * vg * g_th * V)
    a = a0 / (1 + eps * Np)
    wR2 = vg * a * Np / tau_p
    fR = math.sqrt(wR2) / (2 * math.pi)
    gam = K * fR ** 2 + gamma0
    wP2 = wR2 * (1 - 0.5 * gam ** 2 / wR2)
    w3 = math.sqrt(wP2 + math.sqrt(wP2 ** 2 + wR2 ** 2))
    out.update({"N_p": Np, "a_eff": a, "f_R_GHz": fR * 1e-9, "gamma_per_ns": gam * 1e-9,
                "f_P_GHz": math.sqrt(max(wP2, 0.0)) / (2 * math.pi) * 1e-9, "f3dB_GHz": w3 / (2 * math.pi) * 1e-9})
    return out


def spectral_factor(sp, lam, temperature=None):
    """Gain at wavelength lam relative to the gain peak, S = g(lam)/g_peak, from structure.active_region["spectrum"]:
      {"mode": "off"}                                         S = 1 (mode on the gain peak)
      {"mode": "shape", "peak_nm", "fwhm_nm", "shape": "parabolic"|"lorentzian"}
      {"mode": "measured", "lam": [...], "g": [...]}          a measured spectrum, normalized to its maximum
    plus optional "dlam_dT" (nm/K) and "T_ref" (deg C): the spectrum shifts by dlam_dT (T - T_ref).
    The spectral shape is taken as fixed (independent of carrier density). Returns (S, info dict)."""
    import numpy as np
    sp = sp or {}
    mode = sp.get("mode", "off")
    if mode in ("off", None, ""):
        return 1.0, {"mode": "off"}
    shift = 0.0
    if sp.get("dlam_dT") not in (None, "") and temperature is not None:
        shift = float(sp["dlam_dT"]) * (float(temperature) - float(sp.get("T_ref", 23.0) or 23.0))
    if mode == "shape":
        lp, w = float(sp["peak_nm"]) + shift, float(sp["fwhm_nm"])
        if w <= 0:
            raise ValueError("The gain-spectrum FWHM must be positive.")
        u = 2 * (lam - lp) / w                                  # u = +-1 at half maximum
        S = 1 / (1 + u * u) if sp.get("shape") == "lorentzian" else 1 - 0.5 * u * u
        info = {"mode": mode, "peak_nm": lp, "fwhm_nm": w, "shape": sp.get("shape", "parabolic")}
    elif mode == "measured":
        L, G = np.asarray(sp["lam"], float) + shift, np.asarray(sp["g"], float)
        if len(L) < 3:
            raise ValueError("The measured gain spectrum needs at least three points.")
        o = np.argsort(L); L, G = L[o], G[o]
        k = int(np.argmax(G)); gp = G[k]
        if gp <= 0:
            raise ValueError("The measured gain spectrum has no positive gain.")
        if not L[0] <= lam <= L[-1]:
            raise ValueError(f"The lasing wavelength {lam:.2f} nm is outside the measured gain spectrum "
                             f"({L[0]:.1f}-{L[-1]:.1f} nm).")
        S = float(np.interp(lam, L, G)) / gp
        info = {"mode": mode, "peak_nm": float(L[k]), "g_peak_measured": float(gp), "lam_min": float(L[0]), "lam_max": float(L[-1])}
    else:
        raise ValueError(f"Unknown gain-spectrum mode {mode!r}.")
    info.update({"S": float(S), "detuning_nm": float(lam - info["peak_nm"]), "shift_nm": shift})
    if S <= 0:
        raise ValueError(f"The lasing mode ({lam:.2f} nm) is {lam - info['peak_nm']:+.1f} nm from the gain peak, "
                         "where this gain spectrum gives no gain.")
    return float(S), info


def well_current_function(cv, route, well_nm, abc):
    """J_w(g): current density per well (A/cm^2, reaching the well) at peak gain g of that well, or None when
    the route cannot give a current (no fit, or the g(N) route without A, B, C)."""
    if route == "N":
        N = cv.get("N")
        A, B, C = abc
        if not N or not (A > 0 or B > 0 or C > 0):
            return None
        d = well_nm * 1e-7

        def jw(g):
            n = x_of_g(N, g) * 1e18
            return Q * d * (A * n + B * n ** 2 + C * n ** 3)
        return jw
    J = cv.get("J")
    if not J:
        return None
    return lambda g: x_of_g(J, g)


def wells_comparison(jw, n_design, g_peak_design, gamma, S, n_list=(1, 2, 3, 4, 5, 6, 7), points=240,
                     gamma_of_n=None, n_max=12):
    """Gain versus total current density for different numbers of identical wells, with the cavity of the
    design. gamma_of_n(N_w) gives the confinement factor (default: linear, Gamma N_w / N_w,design; for a
    waveguide, re-solve the mode with N_w wells). The mode's loss is Gamma g_th = Gamma S g_peak, so N_w
    wells need a peak gain g_peak,design Gamma_design / Gamma(N_w) each and J_th(N_w) = N_w J_w(that gain).

    With Gamma linear in N_w the J_th-minimizing (real) N_w satisfies J_w / g = dJ_w / dg: each well runs where its
    gain per unit current is highest (tangent from the origin to g(J_w)), N_w,opt = loss / (Gamma_1 S g*); for the
    two-parameter log fit J_w = e J_tr and g* = g_0J (Coldren Ch. 2). The best whole number of wells is also
    reported with gamma_of_n."""
    import numpy as np
    G1 = gamma / n_design
    lin = lambda n: G1 * n
    gfun = gamma_of_n or lin
    loss = gamma * S * g_peak_design                       # modal gain the mode needs (= Gamma g_th)

    def jth(nw, gf=gfun):
        try:
            G = gf(nw)
            if not G > 0:
                return float("inf")
            v = nw * jw(g_peak_design * gamma / G)
        except (OverflowError, ValueError, ZeroDivisionError):
            return float("inf")
        return v if np.isfinite(v) and v > 0 else float("inf")
    ns = sorted(set(int(n) for n in n_list) | {int(n_design)})
    thr = []
    for nw in ns:
        G = gfun(nw)
        g_need = g_peak_design * gamma / G
        thr.append({"n_wells": nw, "gamma": G, "g_peak": g_need, "g_mode": S * g_need, "J_th": jth(nw),
                    "design": nw == n_design})
    finite = [t["J_th"] for t in thr if np.isfinite(t["J_th"])]
    jd = jth(n_design)
    Jmax = 2.5 * max(min(finite) if finite else 0, jd if np.isfinite(jd) else 0)
    if not np.isfinite(Jmax) or Jmax <= 0:
        return None
    curves = []
    for nw in ns:
        G = gfun(nw)
        gs = np.linspace(-0.6 * g_peak_design, g_peak_design * max(n_design, 1) * 3 * max(gamma / G, 1), points * 3)
        J, gg = [], []
        for g in gs:
            try:
                v = nw * jw(float(g))
            except (OverflowError, ValueError, ZeroDivisionError):
                break
            if not np.isfinite(v) or v < 0:
                continue
            J.append(float(v)); gg.append(float(g))
            if v > Jmax:
                break
        curves.append({"n_wells": nw, "design": nw == n_design, "gamma": G, "J": J,
                       "g_mode": [S * g for g in gg], "modal": [G * S * g for g in gg]})
    # optimum with Gamma linear in N_w (continuous N_w), log grid then golden section
    opt = None
    grid = np.exp(np.linspace(np.log(0.25), np.log(64), 400))
    vals = np.array([jth(x, lin) for x in grid])
    if np.isfinite(vals).any():
        k = int(np.nanargmin(np.where(np.isfinite(vals), vals, np.nan)))
        if 0 < k < len(grid) - 1:
            a, b = grid[k - 1], grid[k + 1]
            r = (np.sqrt(5) - 1) / 2
            for _ in range(80):
                c1, c2 = b - r * (b - a), a + r * (b - a)
                if jth(c1, lin) < jth(c2, lin):
                    b = c2
                else:
                    a = c1
            x = 0.5 * (a + b)
            opt = {"n_wells": float(x), "J_th": jth(x, lin), "g_peak_per_well": g_peak_design * n_design / x}
    # best whole number of wells with the chosen Gamma(N_w)
    whole = [(n, jth(n)) for n in range(1, n_max + 1)]
    whole = [w for w in whole if np.isfinite(w[1])]
    best = min(whole, key=lambda w: w[1]) if whole else None
    return {"gamma_1": G1, "loss_modal": loss, "S": S, "J_max": Jmax, "thresholds": thr, "curves": curves,
            "optimum_linear": opt, "best_whole": ({"n_wells": best[0], "J_th": best[1], "gamma": gfun(best[0])}
                                                  if best else None),
            "rolloff": gamma_of_n is not None}


PIPREK = {"k_cm2": 82e-18, "N": (1.25, 0.0, 2400.0),
          "ref": "J. Piprek, P. Abraham, J. E. Bowers, IEEE J. Quantum Electron. 36, 366 (2000)"}


def well_carriers(structure):
    """Absorption by the carriers in the wells, or None when cavity["carrier_loss"] is absent or off. Piprek et al., IEEE J. Sel. Topics
    Quantum Electron. 5, 643 (1999): alpha = Gamma k N, with N the density in the wells at threshold and k in cm^2.

    cavity["carrier_loss"] = {"on", "k_cm2", "N_tr", "g0N"}. Blank k: 82e-18 cm^2, fitted by Piprek et al. (2000) to 1.55 um lasers with six
    wells under 1% compressive strain. The density comes from N_tr and g0N (1e18 cm^-3, cm^-1) if entered, else from the gain
    curve's own density fit, else from a fit to Fig. 8 of the same paper (20 C). Both defaults are only for InP lasers near 1.55 um."""
    c = (structure.cavity or {}).get("carrier_loss") or {}
    if not c.get("on"):
        return None

    def number(key, label):
        v = c.get(key)
        if v in (None, ""):
            return None
        v = float(v)
        if not (math.isfinite(v) and v > 0):
            raise ValueError(f"{label} must be above 0.")
        return v
    k, Ntr, g0 = number("k_cm2", "The absorption coefficient of the carriers"), number("N_tr", "N_tr"), number("g0N", "g_0N")
    near = structure.substrate.material == "InP" and 1450 <= structure.design_wavelength <= 1650
    if k is None and not near:
        raise ValueError("Enter the absorption coefficient k of the carriers in the wells. The default is only for InP lasers near 1550 nm.")
    ar = structure.active_region or {}
    own = curve(ar["curve"])["N"] if ar.get("curve") and ar.get("enabled", True) else None
    if (Ntr is None) != (g0 is None):
        raise ValueError("Enter both N_tr and g_0N for the carriers in the wells, or neither.")
    if Ntr:
        N, src = (Ntr, 0.0, g0), "entered"
    elif own:
        N, src = own, "the gain curve's density fit"
    elif near:
        N, src = PIPREK["N"], PIPREK["ref"] + ", Fig. 8"
    else:
        raise ValueError("The gain curve has no carrier-density fit. Enter N_tr and g_0N for the carriers in the wells.")
    S, _ = spectral_factor(ar.get("spectrum"), structure.design_wavelength, structure.temperature)
    return {"k": k or PIPREK["k_cm2"], "N": N, "S": S, "source": src}


def well_absorption(w, g):
    """(absorption coefficient of the wells' carriers in cm^-1, their density in 1e18 cm^-3) at the material gain g."""
    N = max(x_of_g(w["N"], g / w["S"]), 0.0)
    return w["k"] * 1e18 * N, N


def carrier_loss(w, gamma, base):
    """Solve gamma [g - k N(g)] = base (cm^-1, all other losses and the mirrors). Returns (modal loss of the carriers, density).
    More gain needs more carriers, which absorb more, so beyond some base there is no solution."""
    Ntr, Ns, g0 = w["N"]
    slope = w["k"] * 1e18 * (Ntr + Ns) / (g0 * w["S"])                       # k dN/dg at transparency
    top = -g0 * w["S"] * math.log(slope) if slope < 1 else 0.0               # g - k N is largest here
    net = lambda g: g - well_absorption(w, g)[0]
    if gamma * net(top) < base:
        raise ValueError("The wells do not reach threshold: the absorption by their carriers grows faster than their gain. "
                         "Lower the losses or add wells.")
    lo, hi = 0.0, top
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if gamma * net(mid) < base else (lo, mid)
    a, N = well_absorption(w, hi)
    return gamma * a, N


def carrier_warnings(w, extra):
    out = []
    if extra > 0:
        out.append(f"The extra modal loss of {extra:.3g} cm^-1 is added to the absorption by the carriers in the wells. If it came from a measured "
                   "internal loss, it already contains that absorption: lower it.")
    if w["source"].startswith("J. Piprek"):
        out.append("The gain curve has no carrier-density fit, so the density in the wells follows Piprek et al. (2000), for 1% strained InGaAsP wells.")
    return out


def report(structure, res):
    """Current, efficiency and modulation from structure.active_region and a finished fabry_perot.analyze() result:
    {"enabled", "curve": {...}, "route": "J"|"N", "abc": [A, B, C], "bias_mA", "eps", "gamma0", "spectrum": {...}}.
    With a gain spectrum the mode sees S g_peak, so each well's peak gain must reach g_th / S."""
    ar = structure.active_region or {}
    d = [f.thickness_nm for f in structure.flatten() if f.layer.is_active]
    well = sum(d) / len(d)
    abc = tuple(float(v or 0) for v in (ar.get("abc") or (0, 0, 0)))
    S, spec = spectral_factor(ar.get("spectrum"), res["wavelength"], structure.temperature)
    th = threshold(res["g_th"] / S, len(d), well, curve(ar["curve"]), eta_i=res["eta_i"], width_um=res["width_um"],
                   length_um=res["length_um"], route=ar.get("route", "J"), abc=abc, polarization=res["polarization"], side=res.get("side"))
    th.update(g_th=res["g_th"], g_peak=res["g_th"] / S, spectrum=spec)
    if "a" in th:
        th["a_peak"] = th["a"]
        th["a"] = S * th["a_peak"]                          # differential gain at the lasing wavelength
    if max(d) - min(d) > 0.05 * well:
        th["warnings"].append(f"The active layers differ in thickness ({min(d):.3g} to {max(d):.3g} nm); the mean is used.")
    out = {"threshold": th}
    Ith = th.get("I_th_mA")
    if not Ith or Ith <= 0:
        return out
    bias = ar.get("bias_mA")
    bias = float(bias) if bias not in (None, "") else None
    top = max(5 * Ith, (bias or 0) * 1.5)
    cur = [Ith + (top - Ith) * k / 80 for k in range(81)]
    s1, s2 = res["slope_1_W_per_A"], res["slope_2_W_per_A"]
    out["curves"] = {"I_mA": [0.0] + cur, "P1_mW": [0.0] + [s1 * (i - Ith) for i in cur], "P2_mW": [0.0] + [s2 * (i - Ith) for i in cur]}
    if bias is not None:
        x = max(bias - Ith, 0.0)
        out["bias"] = {"I_mA": bias, "P1_mW": s1 * x, "P2_mW": s2 * x}
    if "a" in th and res["g_th"] > 0:
        eps = ar.get("eps")
        out["modulation"] = modulation(th, res["gamma"], res["tau_p_ps"], res["g_th"], bias, eps=1.5e-17 if eps in (None, "") else float(eps),
                                       gamma0=float(ar.get("gamma0") or 0.0))
    return out


def fit_points(x, g, three=True):
    """Least-squares fit of g = g0 ln[(X + Xs)/(Xtr + Xs)] to measured or simulated (X, g) points.

    For a fixed Xs the model is linear in ln(X + Xs): g = g0 ln(X + Xs) - g0 ln(Xtr + Xs), so g0 and Xtr come from
    a straight-line fit; Xs is then found by a bounded 1-D search (three=True), or held at 0 (two-parameter fit).
    Returns {"fit": (Xtr, Xs, g0), "rms": cm^-1, "two": (Xtr, g0), "rms_two": cm^-1}."""
    import numpy as np
    x, g = np.asarray(x, float), np.asarray(g, float)
    if len(x) < 3 or len(x) != len(g):
        raise ValueError("Give at least three (X, gain) points.")
    if np.any(x <= 0):
        raise ValueError("Carrier or current densities must be positive.")

    def lin(xs):
        u = np.log(x + xs)
        A = np.vstack([u, np.ones_like(u)]).T
        (g0, c), *_ = np.linalg.lstsq(A, g, rcond=None)
        if g0 <= 0:
            return None
        xtr = math.exp(-c / g0) - xs
        r = float(np.sqrt(np.mean((A @ [g0, c] - g) ** 2)))
        return (float(xtr), float(xs), float(g0)), r

    two = lin(0.0)
    if two is None:
        raise ValueError("The points do not rise with density, so no logarithmic fit exists.")
    out = {"two": (two[0][0], two[0][2]), "rms_two": two[1], "fit": two[0], "rms": two[1]}
    if three:
        lo, hi = -0.999 * float(x.min()), 20 * float(x.max())
        grid = np.concatenate([np.linspace(lo, 0, 40, endpoint=False), np.geomspace(1e-3 * float(x.max()), hi, 80)])
        best = min((r for r in (lin(s) for s in grid) if r is not None), key=lambda t: t[1])
        a, b = best[0][1] - 0.1 * abs(hi - lo) / 80, best[0][1] + 0.1 * abs(hi - lo) / 80
        a = max(a, lo)
        for _ in range(60):                                   # golden-section refinement of Xs
            m1, m2 = a + 0.382 * (b - a), a + 0.618 * (b - a)
            r1, r2 = lin(m1), lin(m2)
            if r1 is None or (r2 is not None and r2[1] < r1[1]):
                a = m1
            else:
                b = m2
        cand = lin(0.5 * (a + b))
        if cand and cand[1] < best[1]:
            best = cand
        if best[1] < out["rms"]:
            out["fit"], out["rms"] = best
    return out
