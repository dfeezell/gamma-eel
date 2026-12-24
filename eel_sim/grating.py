"""Distributed-feedback (DFB) lasers: coupling coefficient of a grating in the stack, and the laser's modes.

Settings (structure.cavity["grating"]):

    enabled, layer (name of the layer the grooves start in, at its top face), depth_nm (None = that layer's thickness; a deeper
    groove goes on into the layers below), shape ("rect" | "sine" | "triangle"), duty (part of the period left unetched, "rect"),
    order m, period_nm (None = the Bragg wavelength is the design wavelength), kappa_cm (None = calculated from the grating),
    shift (extra length in the grating, in wavelengths inside the laser; 0.25 = quarter-wave shift), shift_at (its place, 0 to 1),
    R1, R2 (None = the cavity's facet reflectances; 0 is allowed), phase1_deg, phase2_deg, bias (I / I_th for the side-mode suppression)

The grooves are filled with what lies above the layer. Coupling, Coldren et al. [1], Sec. 6.4: the effective index is found for
every groove depth along one period, and kappa = k0 c_m with c_m its Fourier coefficient of order m, which is pi dn/lam for
n + dn cos(2 pi m z / period) and 2 (n2 - n1)/lam for a square first-order grating. Losses in the grooved layers make it complex.
Light that gratings of order 2 and higher radiate out of the waveguide is left out.

Modes: with q = (net modal gain)/2 - i delta and delta = beta - m pi / period, the two waves obey [1, Eqs. 6.37-6.38]

    R' = q R - i kappa exp(-i p) S,    S' = -q S + i kappa exp(i p) R,

where p is the phase of the index modulation at the first facet, a crest at p = 0, and rises by 4 pi shift at the shift. Phase 2 is the same angle seen from the
other facet inward. The facets reflect with +sqrt(R). The boundary conditions give one analytic function of q L; its zeros are
the modes, each with its threshold gain and wavelength. The gain is uniform: spatial hole burning is not calculated.

[1] L. A. Coldren, S. W. Corzine, M. L. Masanovic, Diode Lasers and Photonic Integrated Circuits, 2nd ed., Wiley (2012).
"""
from __future__ import annotations

import math

import numpy as np

from . import fabry_perot, gain as _gain, materials, slab
from .structure import Structure

DEFAULTS = {"enabled": False, "layer": None, "depth_nm": None, "shape": "rect", "duty": 0.5, "order": 1, "period_nm": None, "kappa_cm": None,
            "shift": 0.25, "shift_at": 0.5, "R1": 0.0, "R2": 0.0, "phase1_deg": 0.0, "phase2_deg": 0.0, "bias": 4.0}
BETA_SP, ETA_R = 1.25e-5, 0.8                    # Coldren, Fig. 3.27
C_UM_PS = 299.792458


# ---------------------------------------------------------------- the grating
def settings(s: Structure):
    from .ridge import _num
    o = {**DEFAULTS, **((s.cavity or {}).get("grating") or {})}
    blank = lambda k: o[k] in (None, "")
    if o["shape"] not in ("rect", "sine", "triangle"):
        raise ValueError("The grating's shape must be rect, sine or triangle.")
    o["duty"] = _num(o["duty"], "The duty cycle", 0, 1)
    o["order"] = int(_num(o["order"], "The grating order", 1, 20))
    for k, name in (("depth_nm", "The groove depth"), ("period_nm", "The grating period")):
        o[k] = None if blank(k) else _num(o[k], name, 0, strict=True)
    o["kappa_cm"] = None if blank("kappa_cm") else _num(o["kappa_cm"], "The coupling coefficient", 0, 1e5)
    o["shift"] = _num(o["shift"] or 0, "The phase shift", -1, 1)
    o["shift_at"] = _num(o["shift_at"], "The position of the phase shift", 0, 1)
    for k in ("R1", "R2"):
        r = o[k] if not blank(k) else (s.cavity or {}).get(k)
        o[k] = None if r in (None, "") else _num(r, "A facet reflectance", 0, 1)
    for k in ("phase1_deg", "phase2_deg"):
        o[k] = _num(o[k] or 0, "A facet phase")
    o["bias"] = _num(o["bias"] or 4, "The current over threshold", 1, strict=True)
    return o


def layers(s: Structure):
    """The layers that can hold a grating, from the top. If the design names none yet, also one to start with: the layer above the wells that
    is denser than what fills the grooves and couples most, with a groove depth that keeps kappa L below 2."""
    materials.set_temperature(s.temperature)
    flat, lam = s.flatten(), float(s.design_wavelength)
    nn = fabry_perot._indices(s, flat, lam)                              # nn[i] lies above flat[i], which is nn[i + 1]
    first = next((i for i, f in enumerate(flat) if f.layer.is_active), len(flat))
    out, best = {}, (0.0, None, None)
    chosen = ((s.cavity or {}).get("grating") or {}).get("layer")
    kap = lambda name, h: abs(coupling(s, {**DEFAULTS, "layer": name, "depth_nm": h})["kappa_cm"])
    for i, f in enumerate(flat):
        if f.layer.is_active:
            continue
        new = f.src.name not in out
        out.setdefault(f.src.name, {"name": f.src.name, "nm": f.thickness_nm, "n": float(nn[i + 1].real)})
        if new and not chosen and i < first and f.thickness_nm >= 5 and nn[i + 1].real > nn[i].real and sum(g.thickness_nm for g in flat[i + 1:first]) < 500:
            h = min(50.0, f.thickness_nm / 2)
            best = max(best, (kap(f.src.name, h), f.src.name, h), key=lambda v: v[0])
    k, name, h = best
    if name:
        L = float((s.cavity or {}).get("length_um") or 500.0) * 1e-4
        while h > 1 and k * L > 2:
            h /= 2
            k = kap(name, h)
    return {"layers": list(out.values()), "suggested": name, "depth_nm": h and float(f"{h:.2g}")}


def coupling(s: Structure, o):
    """{"kappa_cm" (complex), "n_mean", "n_crest", "n_groove", "depth_nm", "fill", "profile"} of the grating in the one-dimensional stack."""
    c = s.cavity or {}
    lam, pol = float(s.design_wavelength), str(c.get("polarization") or "TE").upper()
    materials.set_temperature(s.temperature)
    flat = s.flatten()
    d = np.array([f.thickness_nm for f in flat])
    n = fabry_perot._indices(s, flat, lam)
    k = next((i for i, f in enumerate(flat) if f.src.name == o["layer"]), None)
    if k is None:
        raise ValueError(f"The stack has no layer named “{o['layer']}”. Choose the layer that holds the grating." if o["layer"] else "Choose the layer that holds the grating.")
    depth = o["depth_nm"] or float(d[k])
    if depth > d[k:].sum() + 1e-9:
        raise ValueError("The grooves are deeper than the stack below the top of that layer.")
    if any(f.layer.is_active for f, z in zip(flat[k:], np.cumsum(d[k:]) - d[k:]) if z < depth - 1e-9):
        raise ValueError("The grooves cut into the wells. Make them shallower or choose another layer.")
    fill, mode = n[k], int(c.get("mode") or 0)                       # n[k] is the medium above flat[k]
    found = slab.modes(n, d, lam, pol, max_modes=mode + 1)
    if len(found) <= mode:
        raise ValueError(f"The stack does not guide {pol}{mode}.")
    guess = [found[mode].n_eff]

    def index(h):
        """Effective index where the groove is h deep."""
        if h <= 0:
            return guess[0]
        nn, dd, left = [n[0], *n[1:k + 1]], list(d[:k]), h
        nn.append(fill)
        dd.append(h)
        for j in range(k, len(d)):
            cut = min(left, d[j])
            left -= cut
            if d[j] - cut > 1e-9:
                nn.append(n[j + 1])
                dd.append(d[j] - cut)
        return slab.modes(nn + [n[-1]], dd, lam, pol, guess=guess[-1], points=0)[0].n_eff
    h = np.linspace(0, depth, 13)
    ne = []
    for v in h:
        ne.append(index(v))
        guess.append(ne[-1])
    ne = np.array(ne)
    m, x = o["order"], (np.arange(4000) + 0.5) / 4000 - 0.5             # one period, a crest at its middle
    if o["shape"] == "rect":
        cm, mean = (ne[0] - ne[-1]) * math.sin(math.pi * m * o["duty"]) / (math.pi * m), o["duty"] * ne[0] + (1 - o["duty"]) * ne[-1]
        prof = np.where(np.abs(x) < o["duty"] / 2, 0, depth)
    else:
        prof = depth * (0.5 - 0.5 * np.cos(2 * np.pi * x) if o["shape"] == "sine" else 2 * np.abs(x))
        nz = np.interp(prof, h, ne.real) + 1j * np.interp(prof, h, ne.imag)
        cm, mean = np.mean(nz * np.cos(2 * np.pi * m * x)), nz.mean()
    layers = [flat[k].src.name]
    for f, z in zip(flat[k + 1:], np.cumsum(d[k:])[:-1]):
        if z < depth - 1e-9 and f.src.name not in layers:
            layers.append(f.src.name)
    above = s.top.name if k == 0 else flat[k - 1].src.name
    return {"kappa_cm": complex(2 * np.pi / (lam * 1e-7) * cm), "n_mean": float(mean.real), "n_crest": float(ne[0].real), "n_groove": float(ne[-1].real), "depth_nm": depth,
            "fill": above, "layers": layers, "profile": prof}


# ---------------------------------------------------------------- the laser
class Laser:
    """The coupled-wave problem in units of the length: kL (complex), facet amplitudes r1, r2, phases in radians, phase of the shift."""

    def __init__(self, kL, r1=0.0, r2=0.0, p1=0.0, p2=0.0, shift=0.0, at=0.5):
        self.kL, self.r1, self.r2, self.p1, self.p2, self.th, self.at = complex(kL), r1, r2, p1, p2, shift, at

    def _part(self, q, l, p):
        """Transfer matrix of a piece of length l with grating phase p, divided by exp(|Re g| l)."""
        g = np.sqrt(q * q + self.kL ** 2 + 0j)
        g = np.where(g.real < 0, -g, g)
        e = np.exp(-2 * g * l)
        ch, sh = (1 + e) / 2, np.where(np.abs(g) < 1e-9, l, (1 - e) / 2 / np.where(np.abs(g) < 1e-9, 1, g))
        phase = np.exp(1j * (g.imag * l))
        a, b = -1j * self.kL * np.exp(-1j * p), 1j * self.kL * np.exp(1j * p)
        return (phase * (ch + q * sh), phase * a * sh, phase * b * sh, phase * (ch - q * sh)), g.real * l

    def transfer(self, q):
        A, ga = self._part(q, self.at, self.p1)
        B, gb = self._part(q, 1 - self.at, self.p1 + self.th)
        return (B[0] * A[0] + B[1] * A[2], B[0] * A[1] + B[1] * A[3], B[2] * A[0] + B[3] * A[2], B[2] * A[1] + B[3] * A[3]), ga + gb

    def miss(self, q):
        """Zero at a mode. The wave leaves facet 1 as (r1, 1) and must meet S = r2 exp(i(p1 + shift + p2)) R at facet 2."""
        q = np.asarray(q, complex)
        T, g = self.transfer(q)
        R, S = T[0] * self.r1 + T[1], T[2] * self.r1 + T[3]
        return (S - self.r2 * np.exp(1j * (self.p1 + self.th + self.p2)) * R) * np.exp(g - np.abs(q.real))

    def modes(self, count=8, gain=14.0, span=16.0):
        """The zeros q L with the lowest gain, sorted by gain."""
        a, y = np.linspace(-0.05, gain / 2, 57), np.linspace(-span, span, 321)
        F = np.abs(self.miss(a[:, None] - 1j * y[None, :]))
        G = np.pad(F, 1, constant_values=np.inf)
        low = np.ones(F.shape, bool)
        for i, j in ((0, 1), (2, 1), (1, 0), (1, 2), (0, 0), (0, 2), (2, 0), (2, 2)):
            low &= F <= G[i:i + F.shape[0], j:j + F.shape[1]]
        i, j = np.nonzero(low)
        q = a[i] - 1j * y[j]
        with np.errstate(all="ignore"):
            for _ in range(40):
                h = 1e-6
                f = self.miss(q)
                df = (self.miss(q + h) - self.miss(q - h)) / (2 * h)
                step = f / df
                q = q - step * np.minimum(1, 0.3 / np.maximum(np.abs(step), 1e-30))
        good = np.isfinite(q) & (np.abs(step) < 1e-8) & (q.real > 1e-9) & (q.real < gain) & (np.abs(q.imag) < 1.2 * span)
        out = []
        for v in sorted(q[good], key=lambda v: (round(v.real, 7), abs(v.imag))):
            if all(abs(v - w) > 1e-5 for w in out):
                out.append(complex(v))
        return out[:count]

    def field(self, q, z):
        """Forward and backward power along the laser, z from 0 to 1, starting from S = 1 at facet 1."""
        R, S = np.empty(len(z), complex), np.empty(len(z), complex)
        A, ga = self._part(np.array([q]), self.at, self.p1)
        mid = [(A[0] * self.r1 + A[1])[0] * np.exp(ga[0]), (A[2] * self.r1 + A[3])[0] * np.exp(ga[0])]
        for i, v in enumerate(z):
            start, l, p = ((self.r1, 1.0), v, self.p1) if v <= self.at else (mid, v - self.at, self.p1 + self.th)
            T, g = self._part(np.array([q]), l, p)
            e = np.exp(g[0])
            R[i], S[i] = (T[0][0] * start[0] + T[1][0] * start[1]) * e, (T[2][0] * start[0] + T[3][0] * start[1]) * e
        return np.abs(R) ** 2, np.abs(S) ** 2

    def split(self, q):
        """Share of the output that leaves through facet 1."""
        R, S = self.field(q, np.array([0.0, 1.0]))
        a, b = (1 - self.r1 ** 2) * S[0], (1 - self.r2 ** 2) * R[1]
        return float(a / (a + b)) if a + b > 0 else 0.5

    def transmission(self, a, y):
        """|S21|^2 through the laser with the net gain a L (power), against delta L."""
        q = a / 2 - 1j * np.asarray(y)
        T, g = self.transfer(q)
        x = self.r2 * np.exp(1j * (self.p1 + self.th + self.p2))
        # incoming wave t1 at facet 1: R(0) = t1 + r1 S(0) with r1 -> r1, unit determinant of the transfer matrix
        D = (T[3] - x * T[1]) + self.r1 * (T[2] - x * T[0])
        return ((1 - self.r1 ** 2) * (1 - self.r2 ** 2)) / np.abs(D * np.exp(g)) ** 2


def suppression(A0, A1, F0, F1, total, bias):
    """Side-mode suppression in dB, Coldren Eqs. 3.85 and 3.89: A = (net modal gain) L of the two modes, F = share of their light from the
    facet watched, total = (alpha_i + alpha_m) L of the lasing mode."""
    dG = total * BETA_SP * ETA_R / (bias - 1)
    r = F0 * A0 / (F1 * A1) * ((A1 - A0) / dG + 1) if F1 * A1 > 0 else math.inf
    return 10 * math.log10(r) if r > 0 else None


def analyze(s: Structure, base=None, phases=0):
    """The DFB laser made from this stack. base = the finished result of the two-dimensional mode (ridge.analyze), whose gain,
    losses and index are then used; otherwise the one-dimensional ones. phases = N adds the gain margin on an N x N map of both facet phases."""
    o = settings(s)
    one = fabry_perot.analyze(s)
    b = dict(base or one)
    lam, L, ng = float(s.design_wavelength), float(b["length_um"]), float(b["n_g"])
    n1 = one["n_eff"].real
    warns, gr = [], None
    if o["kappa_cm"] is None or o["layer"]:
        try:
            gr = coupling(s, o)
        except ValueError:
            if o["kappa_cm"] is None:
                raise
    kap = complex(o["kappa_cm"]) if o["kappa_cm"] is not None else gr["kappa_cm"]
    if kap.real < 0:                                                  # the crests of this Fourier order lie half a period away
        kap = -kap
    lateral = (float(np.real(b["n_eff"])) - n1) if base else 0.0
    n_mean = (gr["n_mean"] if gr else n1) + lateral
    m = o["order"]
    period = o["period_nm"] or m * lam / (2 * n_mean)
    bragg = ng * lam / (ng - n_mean + m * lam / (2 * period))           # 2 n(lam) period = m lam with the group index
    if abs(bragg - lam) > 0.02 * lam:
        warns.append(f"The grating reflects at {bragg:.1f} nm, far from the design wavelength of {lam:g} nm where the mode and the gain are calculated. Change the period or the wavelength.")
    R1, R2 = (b["R_plane_wave"] if o[k] is None else o[k] for k in ("R1", "R2"))
    if R1 >= 1 and R2 >= 1:
        raise ValueError("Both facets reflect everything, so no light leaves the laser.")
    rad = math.pi / 180
    L_cm = L * 1e-4
    make = lambda p1, p2: Laser(kap * L_cm, math.sqrt(R1), math.sqrt(R2), p1, p2, 4 * math.pi * o["shift"], o["shift_at"])
    las = make(o["phase1_deg"] * rad, o["phase2_deg"] * rad)
    q = las.modes()
    if not q:
        raise ValueError("No mode was found with a net modal gain below 14/L. The grating and the facets reflect too little.")
    to_lam = lambda d: bragg - d * bragg ** 2 / (2 * math.pi * ng * L * 1e3)       # delta L -> nm
    held = float(b.get("alpha_carriers") or 0.0)
    ai = float(b["alpha_i"]) - held
    am = 2 * q[0].real / L_cm
    w = _gain.well_carriers(s)
    if w:
        held = _gain.carrier_loss(w, b["gamma"], ai + am)[0]
    ai += held
    tot, eta = ai + am, float(b["eta_i"])
    F = [las.split(v) for v in q]
    etad = eta * am / tot
    volt = 1239.842 / to_lam(-q[0].imag)
    res = {"kappa_cm": kap.real, "kappa_imag_cm": kap.imag, "kL": abs(kap) * L_cm, "calculated": o["kappa_cm"] is None, "n_mean": n_mean, "period_nm": period, "order": m, "bragg_nm": bragg,
           "R1": R1, "R2": R2, "length_um": L, "wavelength": to_lam(-q[0].imag), "delta_L": -q[0].imag, "alpha_m": am, "alpha_i": ai, "alpha_carriers": held, "modal_gain_th": tot, "g_th": tot / b["gamma"],
           "gamma": b["gamma"], "n_g": ng, "eta_i": eta, "eta_d": etad, "F1": F[0], "slope_1_W_per_A": volt * etad * F[0], "slope_2_W_per_A": volt * etad * (1 - F[0]),
           "tau_p_ps": 1e4 / (C_UM_PS / ng * tot), "polarization": b["polarization"], "width_um": b.get("width_um"), "two_d": bool(base), "bias": o["bias"],
           "fp": {k: b.get(k) for k in ("alpha_m", "g_th", "eta_d")}}
    if gr:
        res["grating"] = {k: gr[k] for k in ("n_crest", "n_groove", "depth_nm", "fill", "layers")}
        res["grating"]["calculated_cm"] = abs(gr["kappa_cm"])
    res["modes"] = [{"wavelength": to_lam(-v.imag), "delta_L": -v.imag, "alpha_m": 2 * v.real / L_cm, "g_th": (ai + 2 * v.real / L_cm) / b["gamma"], "F1": f} for v, f in zip(q, F)]
    if len(q) > 1:
        res["margin_cm"] = 2 * (q[1].real - q[0].real) / L_cm
        watch = (lambda f: f) if F[0] >= 0.5 else (lambda f: 1 - f)
        res["smsr_dB"] = suppression(2 * q[0].real, 2 * q[1].real, watch(F[0]), watch(F[1]), tot * L_cm, o["bias"])
    # distance between the two modes at the edges of the stop band
    lo, hi = [min((abs(v.imag) for v in q if sg * v.imag > 0.3), default=None) for sg in (1, -1)]
    if lo and hi:
        res["stopband_nm"] = (lo + hi) * bragg ** 2 / (2 * math.pi * ng * L * 1e3)
    z = np.unique(np.append(np.linspace(0, 1, 201), o["shift_at"]))
    Rz, Sz = las.field(q[0], z)
    P = Rz + Sz
    mean = float(np.trapezoid(P, z)) if hasattr(np, "trapezoid") else float(np.trapz(P, z))
    res["peak_to_mean"] = float(P.max() / mean)
    y = np.linspace(-15, 15, 1501)
    y = np.unique(np.concatenate([y] + [-v.imag + np.linspace(-0.3, 0.3, 121) for v in q[:2]]))
    T = las.transmission(0.98 * 2 * q[0].real, y)
    out = {"results": res, "profile": {"z_um": z * L, "total": P / mean, "forward": Rz / mean, "backward": Sz / mean}, "spectrum": {"wavelength": to_lam(y)[::-1], "dB": 10 * np.log10(np.maximum(T, 1e-12))[::-1]}}
    if gr and o["kappa_cm"] is not None and abs(gr["kappa_cm"]) > 0 and not 0.5 < abs(kap) / abs(gr["kappa_cm"]) < 2:
        warns.append(f"The entered coupling coefficient, {abs(kap):.3g} cm^-1, is far from the {abs(gr['kappa_cm']):.3g} cm^-1 calculated for this grating.")
    if m > 1:
        warns.append(f"A grating of order {m} also radiates light up and down. That loss and its effect on the choice of mode are not calculated.")
    if res.get("margin_cm") is not None and res["margin_cm"] < 1:
        warns.append(f"The next mode needs only {res['margin_cm']:.2g} cm^-1 more modal gain, so the laser may run in two modes or hop between them. A quarter-wave shift or another facet phase separates them.")
    if res["peak_to_mean"] > 1.6:
        warns.append(f"The light is uneven along the laser (peak {res['peak_to_mean']:.2g} times the average). It would burn a hole in the gain at high power, which is not calculated and can bring in a second mode.")
    if max(R1, R2) > 1e-3:
        warns.append("Cleaving sets the facet phases at random, so lasers from one wafer differ. Use “Try all facet phases” to see the spread.")
    if (s.cavity or {}).get("polarization") == "TM" and gr:
        warns.append("For TM the coupling comes from the effective index of the grooves, which leaves out a correction for the field's direction.")
    res["warnings"] = warns
    ar = s.active_region or {}
    if ar.get("curve") and ar.get("enabled", True):
        r = {**res, "side": b.get("side")}
        try:
            res["active_model"] = _gain.report(s, r)
        except (ValueError, OverflowError) as e:
            res["active_model"] = {"error": str(e)}
    if phases:
        p = np.arange(phases) * 2 * math.pi / phases
        M, W = np.full((phases, phases), np.nan), np.full((phases, phases), np.nan)
        for i, a in enumerate(p):
            for j, c in enumerate(p):
                v = make(a, c).modes(2)
                if len(v) > 1:
                    M[i, j] = 2 * (v[1].real - v[0].real) / L_cm
                if v:
                    W[i, j] = to_lam(-v[0].imag)
        out["phases"] = {"deg": p / rad, "margin_cm": M, "wavelength": W}
    return out
