"""Distributed-Bragg-reflector (DBR) lasers: a gain section between a facet or grating on each side, with passive sections.

    facet 1 | front grating (optional) | gain section | phase section | rear grating (optional) | facet 2

Settings (structure.cavity["dbr"]); the gain section's length is cavity["length_um"]:

    enabled, front and rear ("facet" | "grating"), front_um, rear_um (grating lengths), phase_um (0 = none)
    passive ("same" = the same layers, as after intermixing | "etched" = wells removed, cladding regrown | "butt" = the wells and the dense
    layers next to them replaced by one regrown guide), guide ({"material", "x", "y", "thickness_nm"} of that guide)
    alpha_cm (loss of the passive sections), joint (power transmission of each joint; None = overlap of the two modes)
    layer, depth_nm, shape, duty, order, period_nm, kappa_cm (as for a DFB grating, see grating.py, but in the passive layers)
    R1, R2 (None = the cavity's facet reflectances), phase1_deg, phase2_deg (grating phase at a facet behind a grating)
    cavity_deg (round-trip phase of the mode comb; 0 = with nothing tuned, a mode sits at the Bragg wavelength)
    dn_front, dn_phase, dn_rear (index changes by current or heat), tune_loss_cm (passive loss added per -0.01 of index)
    bias (I / I_th for the side-mode suppression), sweep (largest index change of the tuning curve)

Every grating obeys the coupled-wave equations of grating.py with a uniform loss instead of gain. Seen from the gain section, all that lies
outside it is one complex reflectivity on each side, r1(lam) and r2(lam), exact for any strength and loss of the gratings. As the gain
is confined to one section, a mode is a wavelength where the round-trip phase is a multiple of 2 pi, and

    Gamma g_th = alpha_active + ln(1 / |r1 r2|) / L_active                              (Coldren et al. [1], Sec. 3.6, case (a), exact)

The output through each end follows from the waves in the gain section and the transmission of what lies between it and the facet.
Joints transmit the overlap of the two modes and reflect nothing. The gain does not depend on the wavelength.

[1] L. A. Coldren, S. W. Corzine, M. L. Masanovic, Diode Lasers and Photonic Integrated Circuits, 2nd ed., Wiley (2012).
"""
from __future__ import annotations

import copy
import math

import numpy as np

from . import fabry_perot, gain as _gain, grating, materials, slab
from .structure import Layer, Structure

DEFAULTS = {"enabled": False, "front": "facet", "rear": "grating", "front_um": 100.0, "rear_um": 200.0, "phase_um": 100.0, "passive": "same", "guide": None, "alpha_cm": 5.0,
            "joint": None, "layer": None, "depth_nm": None, "shape": "rect", "duty": 0.5, "order": 1, "period_nm": None, "kappa_cm": None,
            "R1": None, "R2": 0.0, "phase1_deg": 0.0, "phase2_deg": 0.0, "cavity_deg": 0.0, "dn_front": 0.0, "dn_phase": 0.0, "dn_rear": 0.0,
            "tune_loss_cm": 5.0, "bias": 4.0, "sweep": -0.01}
GUIDE = {"material": "InGaAsP", "x": 0.55, "y": 0.0, "thickness_nm": 300.0}


def settings(s: Structure):
    from .ridge import _num
    o = {**DEFAULTS, **((s.cavity or {}).get("dbr") or {})}
    g = grating.settings(_with(s, grating={k: o[k] for k in ("layer", "depth_nm", "shape", "duty", "order", "period_nm", "kappa_cm")}))
    o.update({k: g[k] for k in ("duty", "order", "depth_nm", "period_nm", "kappa_cm")})
    for k in ("front", "rear"):
        if o[k] not in ("facet", "grating"):
            raise ValueError("Each end of the laser is a facet or a grating.")
        o[k + "_um"] = _num(o[k + "_um"], f"The length of the {k} grating", 0, 1e5, strict=True) if o[k] == "grating" else 0.0
    if o["front"] == o["rear"] == "facet":
        raise ValueError("A DBR laser needs a grating at one end at least.")
    if o["passive"] not in ("same", "etched", "butt"):
        raise ValueError("The passive sections have the same layers as the gain section, etched wells or a regrown guide.")
    if o["passive"] == "butt":
        q = {**GUIDE, **(o["guide"] or {})}
        o["guide"] = {"material": q["material"], "x": _num(q["x"] or 0, "The guide's composition x", 0, 1), "y": _num(q["y"] or 0, "The guide's composition y", 0, 1),
                      "thickness_nm": _num(q["thickness_nm"], "The guide's thickness", 0, 1e4, strict=True)}
    o["phase_um"] = _num(o["phase_um"] or 0, "The length of the phase section", 0, 1e5)
    o["alpha_cm"] = _num(o["alpha_cm"] or 0, "The loss of the passive sections", 0, 1e4)
    o["tune_loss_cm"] = _num(o["tune_loss_cm"] or 0, "The loss added by tuning", 0, 1e4)
    if o["joint"] in (None, ""):
        o["joint"] = None
    else:
        o["joint"] = _num(o["joint"], "The transmission of a joint", 0, 1, strict=True)
    for k in ("R1", "R2"):
        r = o[k] if o[k] not in (None, "") else (s.cavity or {}).get(k)
        o[k] = None if r in (None, "") else _num(r, "A facet reflectance", 0, 1)
    for k in ("phase1_deg", "phase2_deg", "cavity_deg"):
        o[k] = _num(o[k] or 0, "A phase")
    for k in ("dn_front", "dn_phase", "dn_rear", "sweep"):
        o[k] = _num(o[k] or 0, "An index change", -0.1, 0.1)
    o["bias"] = _num(o["bias"] or 4, "The current over threshold", 1, strict=True)
    return o


def _with(s, stack=None, **cavity):
    t = copy.copy(s)
    t.cavity = {**(s.cavity or {}), **cavity}
    if stack is not None:
        t.stack = stack
    return t


# ---------------------------------------------------------------- the passive sections
def passive_stack(s: Structure, kind, new=None):
    """The layers of the passive sections. "etched": the wells go, with the dense layers above them and with the barrier between them and a
    stop-etch layer; the cladding above is regrown on what is left. "butt": all dense layers around the wells go, and the guide new takes their place."""
    if kind == "same":
        return s
    materials.set_temperature(s.temperature)
    flat, lam, c = s.flatten(), float(s.design_wavelength), s.cavity or {}
    n = fabry_perot._indices(s, flat, lam)
    act = [i for i, f in enumerate(flat) if f.layer.is_active]
    if not act:
        raise ValueError("The structure has no active layers.")
    k = int(c.get("mode") or 0)
    found = slab.modes(n, [f.thickness_nm for f in flat], lam, str(c.get("polarization") or "TE").upper(), max_modes=k + 1)
    if len(found) <= k:
        raise ValueError("The stack does not guide this mode.")
    ne, a, b = found[k].n_eff.real, act[0], act[-1] + 1
    while a > 0 and n[a].real > ne:                                     # n[a] is the layer above flat[a]
        a -= 1
    j = b
    while j < len(flat) and n[j + 1].real > ne:
        j += 1
    if kind == "butt" or any(n[i + 1].real > ne for i in range(j, len(flat))):
        b = j
    keep = []
    if kind == "butt":
        ref = next(f for f in flat if f.layer.is_active).src
        regrown = Layer(**{**ref.to_dict(), "name": "Regrown guide", "material": new["material"], "x": new["x"], "y": new["y"], "thickness": new["thickness_nm"], "thickness_unit": "nm",
                           "index_mode": "model", "layer_type": "undoped", "doping": 0.0, "absorption": 0.0, "absorption_mode": "manual", "grade": None})
    for f in flat[:a] + (["new"] if kind == "butt" else []) + flat[b:]:
        if f == "new":
            keep.append(regrown)
            continue
        L = copy.copy(f.layer)
        L.name, L.thickness, L.thickness_unit, L.grade = f.src.name, f.thickness_nm, "nm", None
        keep.append(L)
    return _with(s, stack=keep)


def layers(s: Structure):
    """The passive layers that can hold the grating, as grating.layers gives them; the depth it proposes is for the length of the grating."""
    o = {**DEFAULTS, **((s.cavity or {}).get("dbr") or {})}
    ps = passive_stack(s, o["passive"], {**GUIDE, **(o["guide"] or {})})
    long = [float(o[k + "_um"]) for k in ("front", "rear") if o[k] == "grating" and o[k + "_um"]]
    return grating.layers(_with(ps, grating={"layer": o["layer"]}, length_um=max(long, default=200.0)))


def guide(s: Structure, lam):
    """Mode of a stack without gain: (mode, thicknesses, group index)."""
    c = s.cavity or {}
    pol, k = str(c.get("polarization") or "TE").upper(), int(c.get("mode") or 0)
    flat = s.flatten()
    d = [f.thickness_nm for f in flat]
    found = slab.modes(fabry_perot._indices(s, flat, lam), d, lam, pol, max_modes=k + 1) if d else []
    if len(found) <= k:
        raise ValueError("The passive sections do not guide this mode. Choose other passive layers.")
    m = found[k]
    lo, hi = (slab.modes(fabry_perot._indices(s, flat, l), d, l, pol, guess=m.n_eff, points=0)[0].n_eff.real for l in (lam - 1, lam + 1))
    return m, d, m.n_eff.real - lam * (hi - lo) / 2


def overlap(a, da, b, db):
    """Power that one mode hands to the other, |<u1, u2>|^2, with both stacks on the same substrate."""
    za, zb = a.z - sum(da), b.z - sum(db)
    w = np.linspace(min(za[0], zb[0]), max(za[-1], zb[-1]), 6001)
    f = [np.interp(w, z, u.real, 0, 0) + 1j * np.interp(w, z, u.imag, 0, 0) for z, u in ((za, a.u), (zb, b.u))]
    return float(min(1.0, abs(np.vdot(*f)) ** 2 / (np.vdot(f[0], f[0]).real * np.vdot(f[1], f[1]).real)))


# ---------------------------------------------------------------- the laser
class Dbr:
    """The laser in cm. k = 2 pi / lam. p holds: L (gain section), Lf, Lp, Lr, kappa, ng, ngp (group indices), alpha, tune (loss per unit of
    index drop), T (joint), R1, R2, ph1, ph2, comb (radians), kB (of the Bragg wavelength with nothing tuned)."""

    def __init__(self, **p):
        self.__dict__.update(p)
        r1, _ = self.side(np.array([self.kB]), 1)
        r2, _ = self.side(np.array([self.kB]), 2)
        self.zero = self.comb - float(np.angle(r1[0]) + np.angle(r2[0]))

    def side(self, k, end, dn=(0.0, 0.0, 0.0)):
        """Reflectivity and transmission (amplitudes) of everything beyond the gain section at end 1 or 2."""
        Lg, dg = (self.Lf, dn[0]) if end == 1 else (self.Lr, dn[2])
        Lp, dp = (0.0, 0.0) if end == 1 else (self.Lp, dn[1])
        R, ph = (self.R1, self.ph1) if end == 1 else (self.R2, self.ph2)
        r = np.full(len(k), math.sqrt(R) * np.exp(1j * ph if Lg else 0j))
        t = np.full(len(k), math.sqrt(1 - R) + 0j)
        delta = lambda dm: self.ngp * (k - self.kB) + k * dm
        loss = lambda dm: self.alpha + self.tune * max(0.0, -dm)
        if Lg:
            q = (-loss(dg) / 2 - 1j * delta(dg)) * Lg
            M, e = grating.Laser(self.kappa * Lg)._part(q, 1.0, 0.0)
            rin = (r * M[0] - M[2]) / (M[3] - r * M[1])
            t = t * (M[0] + M[1] * rin) * np.exp(e)
            r = rin
        if Lp:
            x = np.exp((-loss(dp) / 2 - 1j * delta(dp)) * Lp)
            r, t = r * x * x, t * x
        if Lg or Lp:
            r, t = r * self.T, t * math.sqrt(self.T)
        return r, t

    def phase(self, k, dn):
        """(round-trip phase, |r1 r2|)."""
        rr = self.side(k, 1, dn)[0] * self.side(k, 2, dn)[0]
        return np.unwrap(np.angle(rr)) - 2 * self.ng * (k - self.kB) * self.L + self.zero, np.abs(rr)

    def window(self, dn=(0.0, 0.0, 0.0)):
        """(lowest, highest k, step): the main reflection peaks and some modes on both sides."""
        fsr = math.pi / (self.ng * self.L + self.ngp * (self.Lf + self.Lp + self.Lr))
        Lg = min(x for x in (self.Lf, self.Lr) if x)
        half = min(max(2.5 * math.hypot(abs(self.kappa), math.pi / Lg) / self.ngp, 4 * fsr), 100 * fsr)
        peaks = [self.kB * self.ngp / (self.ngp + v) for v, x in ((dn[0], self.Lf), (dn[2], self.Lr)) if x]
        return min(peaks) - half, max(peaks) + half, fsr / 24

    def modes(self, dn=(0.0, 0.0, 0.0), count=8):
        """[(k, ln(1/|r1 r2|))] of the modes with the lowest loss, lowest first."""
        lo, hi, step = self.window(dn)
        k = np.linspace(lo, hi, min(6000, int((hi - lo) / step) + 2))
        ph, _ = self.phase(k, dn)
        turn = np.floor(ph / (2 * np.pi))
        i = np.nonzero(turn[1:] != turn[:-1])[0]
        if not len(i):
            return []
        a, b = k[i], k[i + 1]
        aim = 2 * np.pi * np.maximum(turn[i], turn[i + 1])
        x = a + (b - a) * (aim - ph[i]) / (ph[i + 1] - ph[i])
        h = 1e-4 * step
        for _ in range(3):                                                # Newton on the phase, kept inside its interval
            pts = np.concatenate([x - h, x, x + h])
            rr = self.side(pts, 1, dn)[0] * self.side(pts, 2, dn)[0]
            ang = np.angle(rr * np.exp(1j * (self.zero - 2 * self.ng * (pts - self.kB) * self.L))).reshape(3, -1)
            slope = np.angle(np.exp(1j * (ang[2] - ang[0]))) / (2 * h)
            x = np.clip(x - ang[1] / slope, a, b)
        rr = np.abs(self.side(x, 1, dn)[0] * self.side(x, 2, dn)[0])
        keep = (rr > 1e-9) & (slope < 0) & (np.abs(ang[1]) < 0.1)
        return sorted(((float(u), float(-math.log(v))) for u, v in zip(x[keep], rr[keep])), key=lambda m: m[1])[:count]

    def output(self, m, alpha, dn=(0.0, 0.0, 0.0)):
        """(share of the light made in the gain section that leaves through end 1, end 2) for the mode m."""
        k = np.array([m[0]])
        (r1, t1), (r2, t2) = self.side(k, 1, dn), self.side(k, 2, dn)
        r1, t1, r2, t2 = (float(abs(v[0]) ** 2) for v in (r1, t1, r2, t2))
        G = m[1] / self.L                                                 # net gain, cm^-1
        R = r1 * math.exp(G * self.L)                                     # forward power at end 2, with the backward one 1 at end 1
        x = -math.expm1(-G * self.L) / G if G * self.L > 1e-12 else self.L
        made = (G + alpha) * (R * x + x)
        return t1 / made, R * t2 / made


def suppression(m0, m1, out0, out1, total, bias):
    """Side-mode suppression in dB, Coldren Eqs. 3.81 and 3.85; total = Gamma g_th L of the lasing mode, out = its light through the end watched."""
    dG = total * grating.BETA_SP * grating.ETA_R / (bias - 1)
    r = out0 / out1 * ((m1[1] - m0[1]) / dG + 1) if out1 > 0 else math.inf
    return 10 * math.log10(r) if 0 < r < math.inf else None


def analyze(s: Structure, base=None, grid=0):
    """The DBR laser with the gain section of this design. base = the finished result of the two-dimensional mode, as in grating.analyze.
    grid = N adds an N x N map of the wavelength against the index changes of the gratings and of the phase section."""
    o = settings(s)
    one = fabry_perot.analyze(s)
    b = dict(base or one)
    lam, L_um, ng = float(s.design_wavelength), float(b["length_um"]), float(b["n_g"])
    warns = []
    ps = passive_stack(s, o["passive"], o["guide"])
    pm, pd, ngp = guide(ps, lam)
    if o["passive"] == "same":
        ngp, T = ng, 1.0
    else:
        am, ad, _ = guide(s, lam)
        T = overlap(am, ad, pm, pd)
        ngp *= ng / one["n_g"]
    calc_T = T
    T = o["joint"] if o["joint"] is not None else T
    gr = None
    if o["kappa_cm"] is None or o["layer"]:
        try:
            gr = grating.coupling(ps, o)
        except ValueError:
            if o["kappa_cm"] is None:
                raise
    kap = complex(o["kappa_cm"]) if o["kappa_cm"] is not None else gr["kappa_cm"]
    kap = -kap if kap.real < 0 else kap
    lateral = (float(np.real(b["n_eff"])) - one["n_eff"].real) if base else 0.0
    n_mean = (gr["n_mean"] if gr else pm.n_eff.real) + lateral
    m = o["order"]
    period = o["period_nm"] or m * lam / (2 * n_mean)
    bragg = ngp * lam / (ngp - n_mean + m * lam / (2 * period))
    if abs(bragg - lam) > 0.02 * lam:
        warns.append(f"The grating reflects at {bragg:.1f} nm, far from the design wavelength of {lam:g} nm where the mode and the gain are calculated. Change the period or the wavelength.")
    R1, R2 = (b["R_plane_wave"] if o[k] is None else o[k] for k in ("R1", "R2"))
    rad = math.pi / 180
    las = Dbr(L=L_um * 1e-4, Lf=o["front_um"] * 1e-4, Lp=o["phase_um"] * 1e-4, Lr=o["rear_um"] * 1e-4, kappa=kap, ng=ng, ngp=ngp, alpha=o["alpha_cm"], tune=o["tune_loss_cm"] / 0.01,
              T=T, R1=R1, R2=R2, ph1=o["phase1_deg"] * rad, ph2=o["phase2_deg"] * rad, comb=o["cavity_deg"] * rad, kB=2 * math.pi / (bragg * 1e-7))
    to_lam = lambda k: 2 * math.pi / k * 1e7
    dn = (o["dn_front"], o["dn_phase"], o["dn_rear"])
    ms = las.modes(dn)
    if not ms:
        raise ValueError("No mode was found. The grating and the facets reflect too little.")
    held = float(b.get("alpha_carriers") or 0.0)
    ai, am = float(b["alpha_i"]) - held, ms[0][1] / las.L
    w = _gain.well_carriers(s)
    if w:
        held = _gain.carrier_loss(w, b["gamma"], ai + am)[0]
    ai += held
    tot, eta = ai + am, float(b["eta_i"])
    out = [las.output(v, ai, dn) for v in ms]
    lam0 = to_lam(ms[0][0])
    volt = 1239.842 / lam0
    eta1, eta2 = (eta * v for v in out[0])
    h = 1e-3 * las.window(dn)[2]
    ph, _ = las.phase(np.array([ms[0][0] - h, ms[0][0] + h]), dn)
    Lopt = -(ph[1] - ph[0]) / (4 * h)                                     # group index times length, cm
    k0 = np.array([ms[0][0]])
    refl = [float(abs(las.side(k0, e, dn)[0][0]) ** 2) for e in (1, 2)]
    res = {"kappa_cm": kap.real, "kappa_imag_cm": kap.imag, "kL_front": abs(kap) * las.Lf, "kL_rear": abs(kap) * las.Lr, "calculated": o["kappa_cm"] is None,
           "n_passive": pm.n_eff.real + lateral, "n_g": ng, "n_g_passive": ngp, "period_nm": period, "order": m, "bragg_nm": bragg, "joint": T, "joint_overlap": calc_T,
           "front": o["front"], "rear": o["rear"], "R1": R1, "R2": R2, "R_front_seen": refl[0], "R_rear_seen": refl[1], "alpha_passive": o["alpha_cm"],
           "length_um": L_um, "front_um": o["front_um"], "phase_um": o["phase_um"], "rear_um": o["rear_um"], "width_um": b.get("width_um"),
           "wavelength": lam0, "alpha_i": ai, "alpha_carriers": held, "alpha_m": am, "modal_gain_th": tot, "gamma": b["gamma"], "g_th": tot / b["gamma"],
           "eta_i": eta, "eta_d": eta1 + eta2, "F1": eta1 / (eta1 + eta2) if eta1 + eta2 > 0 else 0.5, "slope_1_W_per_A": volt * eta1, "slope_2_W_per_A": volt * eta2,
           "tau_p_ps": 1e12 * Lopt / (2.99792458e10 * tot * las.L), "mode_spacing_nm": lam0 ** 2 * 1e-7 / (2 * Lopt), "optical_length_um": Lopt * 1e4 / ng,
           "polarization": b["polarization"], "two_d": bool(base), "bias": o["bias"], "fp": {k: b.get(k) for k in ("alpha_m", "g_th", "eta_d")}}
    if gr:
        res["grating"] = {k: gr[k] for k in ("n_crest", "n_groove", "depth_nm", "fill", "layers")}
        res["grating"]["calculated_cm"] = abs(gr["kappa_cm"])
    res["modes"] = [{"wavelength": to_lam(v[0]), "alpha_m": v[1] / las.L, "g_th": (ai + v[1] / las.L) / b["gamma"],
                     "eta_1": eta * f[0], "eta_2": eta * f[1]} for v, f in zip(ms, out)]
    watch = 0 if eta1 >= eta2 else 1
    if len(ms) > 1:
        res["margin_cm"] = (ms[1][1] - ms[0][1]) / las.L
        res["smsr_dB"] = suppression(ms[0], ms[1], out[0][watch], out[1][watch], tot * las.L, o["bias"])

    lo, hi, _ = las.window(dn)
    x = np.linspace(hi, lo, 1201)
    spec = {"wavelength": to_lam(x)}
    for e, name in ((1, "front"), (2, "rear")):
        spec[name] = np.abs(las.side(x, e, dn)[0]) ** 2
    result = {"results": res, "spectrum": spec}

    def lasing(v):
        q = las.modes(v, 2)
        if not q:
            return None, None
        if len(q) < 2:
            return to_lam(q[0][0]), None
        f = [las.output(u, ai, v)[watch] for u in q]
        return to_lam(q[0][0]), suppression(q[0], q[1], f[0], f[1], (ai + q[0][1] / las.L) * las.L, o["bias"])
    if o["sweep"]:
        t = np.linspace(0, o["sweep"], 81)
        pts = [lasing((v if las.Lf else 0.0, o["dn_phase"], v if las.Lr else 0.0)) for v in t]
        result["tuning"] = {"dn": t, "wavelength": [p[0] for p in pts], "smsr_dB": [p[1] for p in pts], "bragg": [bragg * (1 + v / ngp) for v in t]}
        if grid:
            u = np.linspace(0, o["sweep"], grid)
            Z = [[lasing((v if las.Lf else 0.0, p, v if las.Lr else 0.0)) for v in u] for p in u]
            result["map"] = {"dn": u, "wavelength": [[c[0] for c in r] for r in Z], "smsr_dB": [[c[1] for c in r] for r in Z]}

    if gr and o["kappa_cm"] is not None and abs(gr["kappa_cm"]) > 0 and not 0.5 < abs(kap) / abs(gr["kappa_cm"]) < 2:
        warns.append(f"The entered coupling coefficient, {abs(kap):.3g} cm^-1, is far from the {abs(gr['kappa_cm']):.3g} cm^-1 calculated for this grating.")
    if m > 1:
        warns.append(f"A grating of order {m} also radiates light up and down. That loss is not calculated.")
    if o["passive"] == "same" and o["alpha_cm"] < 1:
        warns.append("The wells stay in the passive sections. Unless they are intermixed they absorb the laser's light, and the passive loss must include that.")
    if T < 0.9:
        warns.append(f"Each joint loses {100 * (1 - T):.0f}% of the light because the two modes differ. Its reflection is not calculated.")
    if res.get("smsr_dB") is not None and res["smsr_dB"] < 30:
        warns.append("Two modes have nearly the same loss, so the laser may run in both or hop between them. Change the index of the phase section to move a mode to the grating's peak.")
    if (R1 > 1e-3 and las.Lf) or (R2 > 1e-3 and las.Lr):
        warns.append("A facet behind a grating reflects light back through it, with a phase that cleaving leaves to chance.")
    res["warnings"] = warns
    ar = s.active_region or {}
    if ar.get("curve") and ar.get("enabled", True):
        try:
            res["active_model"] = _gain.report(s, {**res, "side": b.get("side")})
            res["active_model"].pop("modulation", None)
        except (ValueError, OverflowError) as e:
            res["active_model"] = {"error": str(e)}
    return result
