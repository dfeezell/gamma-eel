"""Modulator: a reverse-biased passive section behind the laser's output. An electroabsorption modulator (EAM) absorbs more light as the voltage
grows; a Mach-Zehnder modulator turns the phase of one of two arms, so that they cancel.

    laser output -> passive guide (gap_um) -> modulator (length_um) -> facet

Settings (structure.cavity["eam"]):

    enabled, length_um, gap_um, alpha_cm (loss of both sections that does not depend on the voltage), passive ("same" | "etched" | "butt", see
    dbr.passive_stack; None = as in the DBR laser), guide (for "butt"), T_facet (power through the output facet)
    type ("ea" = electroabsorption | "mz" = Mach-Zehnder: two equal arms of length_um between ideal 1:2 and 2:1 couplers, arm 1 driven, arm 2 held at V_on)
    r41_pm_V (linear electro-optic coefficient with the sign for the waveguide's direction on the wafer; 0 leaves the effect out)
    model ("fk" = calculated Franz-Keldysh absorption of the InGaAsP layers | "table" = measured), table ([[reverse volts, modal cm^-1], ...])
    urbach_meV (tail of the absorption edge), Vbi (built-in voltage)
    I_mA (current of the laser; None = the multiple of the threshold set for the laser)
    V_on, V_off (reverse volts), V_max (end of the curves), width_um (of the junction; None = the stripe), R_ohm, C_pad_pF

Franz-Keldysh absorption of a bulk layer in the field F, parabolic bands (Franz 1958, Keldysh 1958; Bennett and Soref [2]):

    alpha(E) = sum over heavy and light holes of A(E) sqrt(theta) pi [Ai'(x)^2 - x Ai(x)^2],  x = (Eg - E) / theta,  theta^3 = (q F hbar)^2 / (2 m_r)

with A(E) sqrt(E - Eg) the absorption without field, from Kane's matrix element [1, App. 8 and Ch. 4]. Below the gap the carriers tunnel along the
field. Heavy holes moving along it take 3/2 and light holes 1/2 of the mean strength for light polarized in the layers, 0 and 2 for light polarized
along the field [1, Ch. 4], and the change of the absorption by the field is weighted with that. The result is convolved with exp(-|dE| / E_U), which
gives the exponential (Urbach) tail of real layers. Excitons and light holes split off by strain are left out.

The field follows from the doping of the layers in the depletion approximation. The index change is the sum of three parts: the absorption change
through the Kramers-Kronig relation (Morrison et al. [3], Eq. 3), the carriers swept out of the depleted layers (free-carrier plasma [4]; band filling is
left out) and, if r41 is entered, the linear electro-optic effect n^3 r41 F / 2 for TE. The chirp parameter is (4 pi / lam) dn / dalpha
([3], Eq. 4), which is -2 dphase / d ln(power) and is used in that form for both types.
The bandwidth is that of a lumped junction, 1 / (2 pi R C) [1, Example 8.7]. Heating, saturation and reflections are left out.

[1] L. A. Coldren, S. W. Corzine, M. L. Masanovic, Diode Lasers and Photonic Integrated Circuits, 2nd ed., Wiley (2012).
[2] B. R. Bennett, R. A. Soref, IEEE J. Quantum Electron. 23, 2159 (1987).
[3] G. B. Morrison et al., Solid-State Electron. 51, 16 (2007).
[4] B. R. Bennett, R. A. Soref, J. A. del Alamo, IEEE J. Quantum Electron. 26, 113 (1990).
"""
from __future__ import annotations

import math

import numpy as np

from . import dbr, fabry_perot, grating, materials
from .structure import Structure

Q, HBAR, M0, C0, EPS0 = 1.602176634e-19, 1.054571817e-34, 9.1093837e-31, 2.99792458e8, 8.8541878e-12
HC = 1239.842                                                             # eV nm
DEFAULTS = {"enabled": False, "length_um": 200.0, "gap_um": 50.0, "alpha_cm": 5.0, "passive": None, "guide": None, "T_facet": 1.0, "type": "ea", "r41_pm_V": 0.0, "model": "fk", "table": None,
            "urbach_meV": 6.0, "Vbi": 0.8, "V_on": 0.0, "V_off": 3.0, "V_max": 5.0, "width_um": None, "R_ohm": 50.0, "C_pad_pF": 0.05, "I_mA": None}


def settings(s: Structure):
    from .ridge import _num
    c = s.cavity or {}
    o = {**DEFAULTS, **(c.get("eam") or {})}
    laser = {**dbr.DEFAULTS, **(c.get("dbr") or {})}
    if o["passive"] is None:
        o["passive"], o["guide"] = (laser["passive"], laser["guide"]) if laser["enabled"] else ("etched", None)
    if o["passive"] not in ("same", "etched", "butt"):
        raise ValueError("The modulator has the same layers as the gain section, etched wells or a regrown guide.")
    if o["passive"] == "butt" and not o["guide"]:
        o["guide"] = laser["guide"]
    o["guide"] = {**dbr.GUIDE, **(o["guide"] or {})}
    o["length_um"] = _num(o["length_um"], "The length of the modulator", 0, 1e5, strict=True)
    o["gap_um"] = _num(o["gap_um"] or 0, "The length of the passive guide", 0, 1e5)
    o["alpha_cm"] = _num(o["alpha_cm"] or 0, "The passive loss", 0, 1e4)
    o["T_facet"] = _num(1.0 if o["T_facet"] in (None, "") else o["T_facet"], "The transmission of the facet", 0, 1, strict=True)
    o["urbach_meV"] = _num(o["urbach_meV"] or 6.0, "The width of the absorption tail", 0.5, 50)
    o["Vbi"] = _num(o["Vbi"] or 0, "The built-in voltage", 0, 5)
    for k, name in (("V_on", "The voltage of the on state"), ("V_off", "The voltage of the off state")):
        o[k] = _num(o[k] or 0, name, 0, 50)
    o["V_max"] = max(_num(o["V_max"] or 5, "The highest voltage", 0, 50, strict=True), o["V_on"], o["V_off"])
    o["I_mA"] = None if o["I_mA"] in (None, "") else _num(o["I_mA"], "The laser's current", 0, 1e5)
    o["R_ohm"] = _num(o["R_ohm"] or 50, "The resistance", 0, 1e5, strict=True)
    o["C_pad_pF"] = _num(o["C_pad_pF"] or 0, "The capacitance of the pad", 0, 1e4)
    w = o["width_um"] or c.get("width_um")
    o["width_um"] = _num(w, "The width of the junction", 0, 1e4, strict=True) if w not in (None, "") else None
    o["r41_pm_V"] = _num(o["r41_pm_V"] or 0, "The electro-optic coefficient", -100, 100)
    if o["type"] not in ("ea", "mz"):
        raise ValueError("The modulator is an electroabsorption or a Mach-Zehnder modulator.")
    if o["type"] == "mz" and o["model"] == "table":
        raise ValueError("A Mach-Zehnder modulator needs the index change, which a table of the absorption at one wavelength does not give. Use the calculated model.")
    if o["model"] not in ("fk", "table"):
        raise ValueError("The absorption is calculated or a measured table.")
    if o["model"] == "table":
        t = sorted((_num(r[0], "A voltage", 0, 100), _num(r[1], "An absorption", 0, 1e6)) for r in (o["table"] or []))
        if len(t) < 2 or any(b[0] <= a[0] for a, b in zip(t, t[1:])):
            raise ValueError("The measured absorption needs two or more points at different voltages.")
        if t[0][0] > min(o["V_on"], o["V_off"]) or t[-1][0] < max(o["V_on"], o["V_off"]):
            raise ValueError(f"The on and off voltages must lie inside the measured range, {t[0][0]:g} to {t[-1][0]:g} V.")
        o["table"], o["V_max"] = t, min(o["V_max"], t[-1][0])
    return o


# ---------------------------------------------------------------- Franz-Keldysh absorption
def airy(x):
    """Ai(x) and Ai'(x): power series near 0, asymptotic series elsewhere (about 1e-7 or better)."""
    x = np.asarray(x, float)
    a, d = np.empty_like(x), np.empty_like(x)
    m = np.abs(x) < 5.5
    v = x[m]
    c1, c2 = 0.355028053887817, 0.258819403792807
    f, g, df, dg = np.ones_like(v), v.copy(), np.zeros_like(v), np.ones_like(v)
    tf, tg = f.copy(), g.copy()
    v3 = v ** 3
    for k in range(1, 60):
        n = 3 * k
        dtf, dtg = tf * v ** 2 / (n - 1), tg * v ** 2 / n                  # derivatives of the next terms
        tf, tg = tf * v3 / (n * (n - 1)), tg * v3 / (n * (n + 1))
        f, g, df, dg = f + tf, g + tg, df + dtf, dg + dtg
    a[m], d[m] = c1 * f - c2 * g, c1 * df - c2 * dg
    u = [1.0]
    for k in range(1, 9):
        u.append(u[-1] * (6 * k - 5) * (6 * k - 3) * (6 * k - 1) / (216 * k * (2 * k - 1)))
    w = [1.0] + [-u[k] * (6 * k + 1) / (6 * k - 1) for k in range(1, 9)]
    m = x >= 5.5
    v = np.minimum(x[m], 100.0)
    z = 2 / 3 * v ** 1.5
    a[m] = np.exp(-z) / (2 * math.sqrt(math.pi) * v ** 0.25) * sum((-1) ** k * u[k] / z ** k for k in range(9))
    d[m] = -np.exp(-z) * v ** 0.25 / (2 * math.sqrt(math.pi)) * sum((-1) ** k * w[k] / z ** k for k in range(9))
    m = x <= -5.5
    v = -x[m]
    z = 2 / 3 * v ** 1.5
    even, odd = (lambda q: sum((-1) ** k * q[2 * k] / z ** (2 * k) for k in range(4))), (lambda q: sum((-1) ** k * q[2 * k + 1] / z ** (2 * k + 1) for k in range(4)))
    s, c = np.sin(z - math.pi / 4), np.cos(z - math.pi / 4)
    a[m] = (c * even(u) + s * odd(u)) / (math.sqrt(math.pi) * v ** 0.25)
    d[m] = v ** 0.25 / math.sqrt(math.pi) * (s * even(w) - c * odd(w))
    return a, d


def bands(y):
    """InGaAsP on InP with the arsenic share y: electron, heavy- and light-hole mass (Adachi, J. Appl. Phys. 53, 8775 (1982)) and Kane energy in
    eV, between InP (20.7) and InGaAs (25.3) (Vurgaftman et al., J. Appl. Phys. 89, 5815 (2001))."""
    return 0.080 - 0.039 * y, 0.46, 0.120 - 0.099 * y + 0.030 * y * y, 20.7 + 4.6 * y


def absorption(E, F, Eg, band, n=3.45, urbach=0.006, te=True):
    """cm^-1 for the photon energies E (uniform grid, eV) in rows, one row for each field in F (V/m)."""
    me, mhh, mlh, Ep = band
    dE = E[1] - E[0]
    half = int(math.ceil(12 * urbach / dE))
    ker = np.exp(-np.abs(np.arange(-half, half + 1)) * dE / urbach)
    ker /= ker.sum()
    X = E[0] + dE * np.arange(-half, len(E) + half)
    F = np.atleast_1d(np.asarray(F, float))
    out = np.zeros((len(F), len(E)))
    for mh, w in ((mhh, 1.5 if te else 0.0), (mlh, 0.5 if te else 2.0)):
        mr = me * mh / (me + mh)
        # pi q^2 hbar / (n c eps0 m0^2 E) |p|^2 (joint density of states with both spins), |p|^2 = m0 Ep / 6
        A = 1e-2 * math.pi * Q ** 2 * HBAR / (n * C0 * EPS0 * M0 ** 2 * X * Q) * (M0 * Ep * Q / 6) * (2 * mr * M0 / HBAR ** 2) ** 1.5 * math.sqrt(Q) / math.pi ** 2
        zero = A * np.sqrt(np.maximum(X - Eg, 0.0))
        for i, f in enumerate(F):
            a = zero
            if f > 1e5:
                th = ((Q * f * HBAR) ** 2 / (2 * mr * M0)) ** (1 / 3) / Q
                x = (Eg - X) / th
                ai, da = airy(x)
                a = zero + w * (A * math.sqrt(th) * math.pi * (da ** 2 - x * ai ** 2) - zero)
            out[i] += np.convolve(a, ker, "valid")
    return np.maximum(out, 0.0)


def kramers_kronig(E, da, i0):
    """Index change at E[i0] from the absorption changes da (cm^-1, rows) on the uniform grid E (eV): dn = (hbar c / pi) P int da / (E^2 - E0^2) dE."""
    dE, E0, da = E[1] - E[0], E[i0], np.atleast_2d(da) * 1e2              # m^-1
    den = E ** 2 - E0 ** 2
    den[i0] = np.inf
    near = (da[:, i0 + 1] - da[:, i0 - 1]) / (4 * E0) - da[:, i0] * dE / (4 * E0 ** 2)      # what the principal value leaves of the middle cell
    return HBAR * C0 / (math.pi * Q) * ((da / den).sum(1) * dE + near)


# ---------------------------------------------------------------- the field in the layers
def field(s: Structure, V, lam):
    """Depletion approximation from the doping: {"z" (nm from the top of the stack), "F" (V/m, one row for each reverse voltage in V, built-in
    voltage included), "width_nm" (depleted), "junction_nm"}."""
    flat = s.flatten()
    outer = [(s.top, -1), *[(f.layer, 0) for f in flat], (s.substrate, 1)]
    far = 4000.0
    d = [far] + [f.thickness_nm for f in flat] + [far]
    sign = {"p-type": -1.0, "n-type": 1.0}
    N = np.array([sign.get(l.layer_type, 0.0) * float(l.doping or 0.0) * 1e6 for l, _ in outer])
    eps = np.array([max(1.0, permittivity(l)) for l, _ in outer])
    p, n = [i for i, v in enumerate(N) if v < 0], [i for i, v in enumerate(N) if v > 0]
    if not p or not n:
        raise ValueError("The modulator needs a p-doped and an n-doped side to put a field across its layers. Set the doping of the claddings.")
    flip = min(p) > max(n)
    if not flip and max(p) > min(n):
        raise ValueError("The p-doped and n-doped layers of the modulator are mixed, so its junction is not clear.")
    e = np.concatenate([[0.0], np.cumsum(d)])
    step = 1.0
    z = np.arange(step / 2, e[-1], step)
    k = np.clip(np.searchsorted(e, z, "right") - 1, 0, len(d) - 1)
    rho, er = Q * N[k], eps[k] * EPS0
    # charge taken from both sides of the junction up to the same amount D: volts as a function of D
    j = int(np.argmax(rho > 0)) if not flip else int(np.argmax(rho < 0))
    left, right = np.abs(rho[:j][::-1]) * step * 1e-9, np.abs(rho[j:]) * step * 1e-9
    cl, cr = np.cumsum(left), np.cumsum(right)
    top = 0.999 * min(cl[-1], cr[-1])
    D = np.linspace(0, 1, 400)[1:] ** 2 * top

    def profile(q):
        return np.concatenate([np.maximum(q - cl, 0)[::-1], np.maximum(q - cr + right, 0)]) / er

    def depleted(q):                                                       # part of each cell without carriers
        return np.concatenate([np.clip((q - cl + left) / np.maximum(left, 1e-30), 0, 1)[::-1], np.clip((q - cr + right) / np.maximum(right, 1e-30), 0, 1)])
    volts = np.array([profile(q).sum() * step * 1e-9 for q in D])
    out, width, gone = [], [], []
    for v in np.atleast_1d(V):
        if v > volts[-1]:
            raise ValueError(f"The layers are fully depleted before {v:.1f} V. Raise the doping of the claddings or lower the voltage.")
        q = float(np.interp(v, np.concatenate([[0], volts]), np.concatenate([[0], D])))
        out.append(profile(q))
        gone.append(depleted(q))
        undoped = (rho == 0) & (out[-1] > 0)
        width.append(float(np.where(rho == 0, undoped, gone[-1]).sum() * step))
    return {"z": z - far, "F": np.array(out), "width_nm": np.array(width), "eps": er / EPS0, "swept": np.array(gone) * np.abs(rho) / Q, "ptype": rho < 0}


def permittivity(layer):
    """Static relative permittivity: InP 12.5 and InGaAs 13.9 (linear in y), GaAs 12.9, GaN 8.9."""
    m = str(layer.material)
    if m in ("InGaAsP", "InGaAsP_xy"):
        return 12.5 + 1.4 * float((layer.x if m == "InGaAsP" else layer.y) or 0)
    if m == "InGaAs":
        return 13.9
    return 8.9 if "N" in m.replace("In", "") and m.endswith("N") else 12.5 if m.startswith("InP") else 12.9


# ---------------------------------------------------------------- the modulator
def light(s: Structure, o, base=None):
    """{"kind", "wavelength", "I_mA", "I_th_mA", "power_mW"} of the DBR, SGDBR or DFB laser of this design, at its end 1; None for a Fabry-Perot laser."""
    c = s.cavity or {}
    kind = "dbr" if (c.get("dbr") or {}).get("enabled") else "grating" if (c.get("grating") or {}).get("enabled") else None
    if not kind:
        return None
    r = (dbr if kind == "dbr" else grating).analyze(s, base)["results"]
    out = {"kind": "DBR" if kind == "dbr" else "DFB", "wavelength": r["wavelength"], "I_mA": None, "I_th_mA": None, "power_mW": None}
    Ith = ((r.get("active_model") or {}).get("threshold") or {}).get("I_th_mA")
    if Ith:
        I = o["I_mA"] if o["I_mA"] is not None else r["bias"] * Ith
        out.update(I_th_mA=Ith, I_mA=I, power_mW=max(0.0, I - Ith) * r["slope_1_W_per_A"])
    return out


def analyze(s: Structure, base=None, lam=None):
    """The modulator behind end 1 of this design's laser. base: as in dbr.analyze; lam: another wavelength (nm), without the laser."""
    o = settings(s)
    laser = None if lam else light(s, o, base)
    lam = float(lam or (laser or {}).get("wavelength") or s.design_wavelength)
    ps = dbr.passive_stack(s, o["passive"], o["guide"])
    warns = []
    flat = ps.flatten()
    mode, d, _ = dbr.guide(ps, lam)
    te = str((s.cavity or {}).get("polarization") or "TE").upper() == "TE"
    V = np.unique(np.round(np.concatenate([np.linspace(0, o["V_max"], 61), [o["V_on"], o["V_off"]]]), 6))
    res = {"laser": laser["kind"] if laser else None, "model": o["model"], "wavelength": lam, "length_um": o["length_um"], "gap_um": o["gap_um"], "n_eff": mode.n_eff.real, "V_on": o["V_on"], "V_off": o["V_off"]}
    out = {"results": res}
    fld = None
    try:
        fld = field(ps, V + o["Vbi"], lam)
    except ValueError as e:
        if o["model"] == "fk":
            raise
        warns.append(str(e) + " The bandwidth is not calculated.")
    dn = None
    if o["model"] == "table":
        t = np.array(o["table"])
        V = V[V >= t[0, 0]]
        if fld:
            fld = {**fld, "F": fld["F"][-len(V):], "width_nm": fld["width_nm"][-len(V):]}
        alpha = np.interp(V, t[:, 0], t[:, 1])
        res["alpha_cm"] = o["alpha_cm"]
        warns.append("Chirp needs the absorption at all wavelengths, so it is not calculated from a table at one wavelength.")
    else:
        n_layer = fabry_perot._indices(ps, flat, lam)
        edges = np.concatenate([[0], np.cumsum(d)])
        zf = fld["z"]
        u2 = np.interp(zf, mode.z, np.abs(mode.u) ** 2, 0, 0)
        norm = np.trapezoid(np.abs(mode.u) ** 2, mode.z) if hasattr(np, "trapezoid") else np.trapz(np.abs(mode.u) ** 2, mode.z)
        absorbing = [(i, f) for i, f in enumerate(flat) if f.layer.material == "InGaAsP" and f.layer.index_mode == "model"]
        if not absorbing:
            raise ValueError("The calculated absorption covers layers of lattice-matched InGaAsP. For other layers enter a measured table.")
        other = sorted({f.src.name for f in flat if str(f.layer.material).startswith("InGaAs") and not any(f is q for _, q in absorbing)})
        if other:
            warns.append(f"The voltage-dependent absorption of {', '.join(other)} is left out: the calculation covers lattice-matched InGaAsP with a calculated index only. Etch the wells away or enter a measured table.")
        E0 = HC / lam
        gaps = [materials.bandgap("InGaAsP", f.layer.x, 0) for _, f in absorbing]
        if E0 > min(gaps):
            warns.append(f"The light has more energy than the band gap ({HC / min(gaps):.0f} nm), so the modulator absorbs strongly without a voltage.")
        dE = 0.0015
        E = E0 + dE * np.arange(-round(0.25 / dE), round(0.75 / dE) + 1)
        i0 = int(np.argmin(np.abs(E - E0)))
        alpha, spec = np.zeros(len(V)), np.zeros((len(V), len(E)))
        Fmax = float(fld["F"].max())
        Fg = np.linspace(0, 1, 28) ** 1.5 * Fmax
        res["confinement"] = 0.0
        layers = []
        for (i, f), Eg in zip(absorbing, gaps):
            a = absorption(E, Fg, Eg, bands(f.layer.x), n_layer[i + 1].real, o["urbach_meV"] * 1e-3, te)
            m = (zf >= edges[i]) & (zf < edges[i + 1])
            w = u2[m] / norm * (n_layer[i + 1].real / mode.n_eff.real)              # 1 nm steps; modal per material absorption, TE
            res["confinement"] += float(w.sum())
            layers.append({"name": f.src.name, "gap_nm": HC / Eg, "confinement": float(w.sum())})
            for v in range(len(V)):
                x = np.interp(fld["F"][v][m], Fg, np.arange(len(Fg)))
                lo = np.minimum(x.astype(int), len(Fg) - 2)
                q = np.bincount(lo, w * (1 - x + lo), len(Fg)) + np.bincount(lo + 1, w * (x - lo), len(Fg))
                spec[v] += q @ a
        alpha = spec[:, i0]
        dn = kramers_kronig(E, spec - spec[0], i0)
        w = u2 / norm / mode.n_eff.real                                      # weight of a change of n^2 / 2
        n = np.interp(zf, edges[1:] - np.array(d) / 2, [x.real for x in n_layer[1:-1]])
        mass = np.where(fld["ptype"], 0.46, 0.05)
        plasma = Q ** 2 * (lam * 1e-9) ** 2 / (8 * math.pi ** 2 * C0 ** 2 * EPS0 * mass * M0)             # times N / n = -dn
        parts = {"absorption": dn, "carriers": (fld["swept"] - fld["swept"][0]) @ (w * plasma),
                 "electro-optic": (fld["F"] - fld["F"][0]) @ (w * n ** 4 / 2) * o["r41_pm_V"] * 1e-12 * te}
        dn = sum(parts.values())
        res["layers"], res["alpha_cm"] = layers, o["alpha_cm"]
        pick = np.searchsorted(E, HC / np.linspace(lam - 60, lam + 60, 61))
        out["spectrum"] = {"wavelength": HC / E[pick], "V": [float(V[j]) for j in np.linspace(0, len(V) - 1, 7).astype(int)],
                           "alpha": [spec[j][pick] for j in np.linspace(0, len(V) - 1, 7).astype(int)]}
    L, Lg = o["length_um"] * 1e-4, o["gap_um"] * 1e-4
    dB = 10 / math.log(10)
    trans = -dB * ((alpha + o["alpha_cm"]) * L + o["alpha_cm"] * Lg) + dB * math.log(o["T_facet"])
    ion, ioff = (int(np.argmin(np.abs(V - o[k]))) for k in ("V_on", "V_off"))
    phase = None if dn is None else 2 * math.pi / (lam * 1e-7) * dn * L
    if o["type"] == "mz":
        a = np.exp(-alpha * L / 2 + 1j * phase)
        E_out = (a + a[ion]) / 2
        trans += dB * (np.log(np.maximum(np.abs(E_out) ** 2, 1e-12)) + alpha * L)
        turn = np.abs(phase - phase[ion])
        far = np.nonzero(turn >= math.pi)[0]
        far = far[far > ion]
        res["V_pi"] = float(np.interp(math.pi, turn[ion:far[0] + 1], V[ion:far[0] + 1])) if len(far) else None
        if not len(far):
            warns.append(f"The phase turns by {turn[-1] / math.pi:.2f} pi up to {V[-1]:.3g} V, so the arms don't cancel completely. Make them longer.")
        phase = np.unwrap(np.angle(E_out))
    slope = -np.gradient(trans, V)
    k = int(np.argmax(slope))
    res.update(insertion_dB=-float(trans[ion]), extinction_dB=float(trans[ion] - trans[ioff]), alpha_on=float(alpha[ion]), alpha_off=float(alpha[ioff]),
               slope_max=float(slope[k]), V_slope=float(V[k]))
    res["type"] = o["type"]
    out["curve"] = {"V": V, "transmission_dB": trans, "alpha": alpha, "slope_dB_per_V": slope}
    if dn is not None:
        res["F_max_kV_cm"] = float(fld["F"][ioff].max()) / 1e5
        res["dn_off"] = float(dn[ioff] - dn[ion])
        ln = trans / dB
        gl = np.gradient(ln, V)
        chirp = -2 * np.gradient(phase, V) / np.where(np.abs(gl) > 0.02, gl, np.nan)
        out["curve"].update(dn=dn, chirp=[float(c) if np.isfinite(c) else None for c in chirp])
        out["curve"]["dn_parts"] = parts
        if abs(ln[ioff] - ln[ion]) > 1e-6:
            res["chirp"] = float(-2 * (phase[ioff] - phase[ion]) / (ln[ioff] - ln[ion]))
    if fld:
        W = fld["width_nm"]
        res["depletion_nm"] = float(W[ioff])
        show = fld["z"] > -300
        show &= fld["z"] < sum(d) + 300
        out["field"] = {"z": fld["z"][show][::4], "V_on": float(V[ion]), "V_off": float(V[ioff]), "on": fld["F"][ion][show][::4] / 1e5, "off": fld["F"][ioff][show][::4] / 1e5}
        if o["width_um"]:
            er = float(np.mean(fld["eps"][fld["F"][ioff] > 0]))
            C = er * EPS0 * o["width_um"] * 1e-6 * L * 1e-2 / (W * 1e-9) * 1e12 + o["C_pad_pF"]
            f3 = 1e3 / (2 * math.pi * o["R_ohm"] * C)
            res["C_pF"], res["f3dB_GHz"] = float(C[ioff]), float(f3[ioff])
            out["curve"]["f3dB_GHz"] = f3
    if laser and laser.get("power_mW") is not None:
        P = float(laser["power_mW"])
        res.update(power_in_mW=P, power_on_mW=P * 10 ** (trans[ion] / 10), power_off_mW=P * 10 ** (trans[ioff] / 10), I_mA=laser["I_mA"], I_th_mA=laser["I_th_mA"])
        both = 1.0 if o["type"] == "ea" else 0.5                             # light in the driven arm
        share = both * alpha / np.maximum(alpha + o["alpha_cm"], 1e-12) * -np.expm1(-(alpha + o["alpha_cm"]) * L) * math.exp(-o["alpha_cm"] * Lg)
        res["photocurrent_on_mA"], res["photocurrent_off_mA"] = (float(P * share[i] * lam / HC) for i in (ion, ioff))
    if not laser and not lam:
        warns.append("No DFB or DBR laser is switched on, so the modulator is shown alone. Behind a Fabry-Perot laser there is no mirror for the light to pass.")
    if o["V_off"] <= o["V_on"]:
        warns.append("The off state needs the higher reverse voltage.")
    res["warnings"] = warns
    return out
