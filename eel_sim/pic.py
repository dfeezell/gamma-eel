"""Photonic circuits: parts joined at their ports, solved as one scattering problem at every wavelength.

Settings (structure.cavity["pic"]):

    enabled, guide (lateral.GUIDE: width_um, etch_nm, n_fill, loss_dB_cm, stack)
    span_nm, points (of the spectrum around the laser's wavelength), sweep ({"part", "param", "from", "to"} or None)
    parts: [{"id", "type", "x", "y", "flip", ... values as in PARTS}, ...]   x, y, flip: only for the drawing
    wires: [[[id, port], [id, port]], ...]   port: 0, 1, ... in the order of PORTS

Every part gives a matrix S with b = S a (a: waves entering, b: waves leaving its ports) [1, Ch. 3]. The wires make each entering wave the wave that
leaves at the other end, a = C b + e with the laser's light e, so

    b = (1 - S C)^-1 S e

holds at once for rings, mirrors and interferometers, with all round trips. Steady state, one polarization, one lateral mode. The guides' data come
from lateral.py, the modulator from eam.py. Amplifiers have a fixed gain: saturation, noise and the lasing of a loop are left out (a loop with
more gain than loss is reported). The laser takes back no light.

[1] L. A. Coldren, S. W. Corzine, M. L. Masanovic, Diode Lasers and Photonic Integrated Circuits, 2nd ed., Wiley (2012).
"""
from __future__ import annotations

import math

import numpy as np

from . import eam, lateral
from .structure import Structure

SIDES = {"laser": (0, 1), "output": (1, 0), "guide": (1, 1), "bend": (1, 1), "phase": (1, 1), "modulator": (1, 1), "amplifier": (1, 1), "grating": (1, 1),
         "mirror": (1, 1), "coupler": (2, 2), "mmi12": (1, 2), "mmi22": (2, 2)}                              # ports on the left and on the right
NAMES = {"laser": "Laser", "output": "Output", "guide": "Waveguide", "bend": "Bend", "phase": "Phase shifter", "modulator": "Modulator", "amplifier": "Amplifier",
         "grating": "Grating mirror", "mirror": "Mirror", "coupler": "Directional coupler", "mmi12": "1×2 splitter", "mmi22": "2×2 splitter"}
PARTS = {
    "laser": {"power_mW": None, "wavelength": None}, "output": {"A_per_W": 1.0},
    "guide": {"length_um": 100.0}, "bend": {"radius_um": 200.0, "angle_deg": 90.0, "deep": False},
    "phase": {"length_um": 200.0, "phase_deg": 0.0}, "modulator": {"length_um": 200.0, "V": 0.0}, "amplifier": {"length_um": 300.0, "gain_dB": 10.0},
    "grating": {"length_um": 200.0, "kappa_cm": 50.0, "wavelength": None}, "mirror": {"R": 0.3},
    "coupler": {"length_um": 200.0, "gap_um": 1.0, "gap_etch_nm": None, "kappa": None, "loss_dB": 0.0},
    "mmi12": {"width_um": 8.0, "length_um": None, "spacing_um": None, "ideal": False, "loss_dB": 0.0},
    "mmi22": {"width_um": 8.0, "length_um": None, "spacing_um": None, "ideal": False, "loss_dB": 0.0}}
LIMITS = {"power_mW": (0, 1e5), "wavelength": (200, 2e4), "A_per_W": (0, 10), "length_um": (0, 1e6), "radius_um": (1, 1e6), "angle_deg": (0, 3600), "phase_deg": (-1e5, 1e5),
          "V": (0, 50), "gain_dB": (-100, 60), "kappa_cm": (0, 1e5), "R": (0, 1), "gap_um": (0, 100), "gap_etch_nm": (0, 1e5), "kappa": (0, 1), "loss_dB": (0, 100), "width_um": (0, 200), "spacing_um": (0, 200)}
WORDS = {"power_mW": "power", "wavelength": "wavelength", "A_per_W": "responsivity", "length_um": "length", "radius_um": "radius", "angle_deg": "angle", "phase_deg": "phase", "V": "voltage",
         "gain_dB": "gain", "kappa_cm": "coupling coefficient", "R": "reflectance", "gap_um": "gap", "gap_etch_nm": "etch depth in the gap", "kappa": "power coupling", "loss_dB": "extra loss",
         "width_um": "width", "spacing_um": "spacing of the guides"}
SWEEPS = ("length_um", "radius_um", "phase_deg", "V", "gain_dB", "kappa", "kappa_cm", "R", "loss_dB", "wavelength", "gap_um", "width_um")
DEFAULTS = {"enabled": False, "guide": None, "span_nm": 10.0, "points": 2001, "sweep": None, "parts": [], "wires": []}
DB = 10 / math.log(10)


def settings(s: Structure):
    from .ridge import _num
    o = {**DEFAULTS, **((s.cavity or {}).get("pic") or {})}
    g = o["guide"] = {**lateral.GUIDE, **(o["guide"] or {})}
    g["width_um"] = _num(g["width_um"], "The width of the waveguide", 0.1, 50)
    g["n_fill"] = _num(1.0 if g["n_fill"] in (None, "") else g["n_fill"], "The index beside the waveguide", 1, 5)
    g["loss_dB_cm"] = _num(g["loss_dB_cm"] or 0, "The propagation loss", 0, 1e4)
    if g["etch_nm"] not in (None, ""):
        g["etch_nm"] = _num(g["etch_nm"], "The etch depth", 0, 2e4, strict=True)
    if g["stack"] not in (None, "", "same", "etched", "butt"):
        raise ValueError("The waveguide has the same layers as the gain section, etched wells or a regrown guide.")
    o["span_nm"] = _num(o["span_nm"] or 10, "The width of the spectrum", 0, 100, strict=True)
    o["points"] = int(_num(o["points"] or 2001, "The number of wavelengths", 11, 10001))
    parts, ids = [], set()
    for p in o["parts"]:
        if p.get("type") not in PARTS:
            raise ValueError(f"The circuit has a part of an unknown kind: {p.get('type')}.")
        q = {**PARTS[p["type"]], **p}
        q["name"] = str(p.get("name") or NAMES[p["type"]])
        if q["id"] in ids:
            raise ValueError("Two parts of the circuit have the same number.")
        ids.add(q["id"])
        for k in PARTS[p["type"]]:
            if k in LIMITS and q[k] not in (None, ""):
                q[k] = _num(q[k], f"{q['name']}: the {WORDS[k]}", *LIMITS[k])
            elif k in LIMITS:
                q[k] = PARTS[p["type"]][k]
        parts.append(q)
    o["parts"] = parts
    if len(parts) > 60:
        raise ValueError("A circuit can have up to 60 parts.")
    return o


def ports(kind):
    return sum(SIDES[kind])


class Circuit:
    def __init__(self, s: Structure, o, base=None):
        self.s, self.o, self.base, self.parts = s, o, base, o["parts"]
        lasers = [p for p in self.parts if p["type"] == "laser"]
        if len(lasers) != 1:
            raise ValueError("Add one laser to the circuit." if not lasers else "The circuit has several lasers. This version solves one at a time.")
        if not any(p["type"] == "output" for p in self.parts):
            raise ValueError("Add at least one output to the circuit.")
        self.laser, self.warnings, self.source = lasers[0], [], None
        lam, power = self.laser["wavelength"], self.laser["power_mW"]
        if lam is None or power is None:
            c = s.cavity or {}
            if (c.get("dbr") or {}).get("enabled") or (c.get("grating") or {}).get("enabled"):
                r = eam.light(s, {"I_mA": (c.get("eam") or {}).get("I_mA")}, base)
                self.source = {k: r[k] for k in ("kind", "I_mA", "power_mW", "wavelength")}
                lam = r["wavelength"] if lam is None else lam
                power = r["power_mW"] if power is None else power
        self.lam, self.power = float(lam or s.design_wavelength), 1.0 if power is None else float(power)
        self.guide = lateral.Guide.of(s, {**o["guide"], "stack": o["guide"]["stack"] or None}, self.lam)
        self.base_guide = lateral.straight(self.guide)
        if self.base_guide["multimode"]:
            self.warnings.append("The waveguide also holds a second lateral mode. The circuit is solved with the first one only; a narrower guide avoids the second.")
        self.first, k = {}, 0
        for p in self.parts:
            self.first[p["id"]] = k
            k += ports(p["type"])
        self.n = k
        self.C = np.zeros((k, k))
        used = set()
        for a, b in o["wires"]:
            i, j = (self._port(q) for q in (a, b))
            if i in used or j in used or i == j:
                raise ValueError("A port of the circuit has more than one connection.")
            used |= {i, j}
            self.C[i, j] = self.C[j, i] = 1
        self.open = [i for i in range(k) if i not in used]
        self.notes, self._eam = {}, {}

    def _port(self, q):
        kind = next((p["type"] for p in self.parts if p["id"] == q[0]), None)
        if kind is None or not 0 <= int(q[1]) < ports(kind):
            raise ValueError("A connection of the circuit leads to a part or port that does not exist.")
        return self.first[q[0]] + int(q[1])

    def label(self, i):
        for p in self.parts:
            k = i - self.first[p["id"]]
            if 0 <= k < ports(p["type"]):
                left = SIDES[p["type"]][0]
                side, no, many = ("left", k, left) if k < left else ("right", k - left, SIDES[p["type"]][1])
                return p["name"] + (f", {side}" + (f" {no + 1}" if many > 1 else "") if ports(p["type"]) > 1 else "")

    def modulator(self, V):
        if not self._eam:
            c = dict(self.s.cavity or {})
            was = {k: v for k, v in (c.get("eam") or {}).items() if k not in ("type",)}
            top = max([5.0, float(was.get("V_max") or 0), *[p["V"] for p in self.parts if p["type"] == "modulator"], *[float((self.o["sweep"] or {}).get(k) or 0) for k in ("from", "to") if (self.o["sweep"] or {}).get("param") == "V"]])
            table = was.get("model") == "table"
            c["eam"] = {**was, "passive": self.guide.stack, "V_max": top}
            s = Structure(**{**{k: getattr(self.s, k) for k in self.s.__dataclass_fields__}, "cavity": c})
            r = eam.analyze(s, lam=self.lam)
            q = r["curve"]
            self._eam = {"V": q["V"], "alpha": q["alpha"], "dn": q.get("dn", np.zeros(len(q["V"])))}
            for w in r["results"]["warnings"]:
                if "bandwidth" not in w and "off state" not in w:
                    self.warnings.append("Modulator: " + w)
            if table:
                self.warnings.append("The modulators use the measured absorption of the Modulator tab, which gives no phase change.")
        q = self._eam
        if not q["V"][0] <= V <= q["V"][-1] + 1e-9:
            raise ValueError(f"The modulator's absorption is known from {q['V'][0]:g} to {q['V'][-1]:g} V only.")
        return float(np.interp(V, q["V"], q["alpha"])), float(np.interp(V, q["V"], q["dn"]))

    def matrix(self, p, lam):
        """S of one part, array (len(lam), ports, ports)."""
        kind, m = p["type"], ports(p["type"])
        S = np.zeros((len(lam), m, m), complex)
        g, c, d = self.guide, self.base_guide["n"], lam - self.guide.lam[0]
        k = 2 * math.pi / (lam * 1e-3)                                    # per um
        a0 = self.o["guide"]["loss_dB_cm"] / DB * 1e-4 / 2                # field loss per um
        run = lambda n, L: np.exp((1j * k * lateral.at(n, d) - a0) * L)
        L = p.get("length_um") or 0.0
        note = {}
        if kind in ("laser", "output"):
            return S
        if kind in ("guide", "phase", "amplifier", "modulator", "bend"):
            t = run(c, L)
            if kind == "phase":
                t = t * np.exp(1j * math.radians(p["phase_deg"]))
            elif kind == "amplifier":
                t = np.exp(1j * k * lateral.at(c, d) * L) * 10 ** (p["gain_dB"] / 20)
            elif kind == "modulator":
                al, dn = self.modulator(p["V"])
                t = t * np.exp(-al * 1e-4 * L / 2 + 1j * k * dn * L)
                note = {"absorption (cm⁻¹)": al, "phase (°)": math.degrees(2 * math.pi / (self.lam * 1e-3) * dn * L)}
            elif kind == "bend":
                b = lateral.bend(g, p["radius_um"], p["deep"])
                L = p["radius_um"] * math.radians(p["angle_deg"])
                t = run(b["n"], L) * math.exp(-b["alpha_um"] * L / 2) * b["joint"]          # two joints, each sqrt(joint) for the field
                note = {"length (µm)": L, "radiation (dB)": DB * b["alpha_um"] * L, "two joints (dB)": -2 * DB * math.log(b["joint"])}
            S[:, 1, 0] = S[:, 0, 1] = t
        elif kind == "mirror":
            S[:, 0, 0] = S[:, 1, 1] = math.sqrt(p["R"])
            S[:, 1, 0] = S[:, 0, 1] = 1j * math.sqrt(1 - p["R"])
        elif kind == "grating":
            lb = p["wavelength"] or self.lam
            K = 2 * math.pi / (lb * 1e-3) * lateral.at(c, lb - g.lam[0])                     # pi / period
            kap, dl = p["kappa_cm"] * 1e-4, k * lateral.at(c, d) - K + 1j * a0
            q = np.sqrt(kap ** 2 - dl ** 2 + 0j)
            q = np.where(np.abs(q) < 1e-12, 1e-12, q)
            den = q * np.cosh(q * L) - 1j * dl * np.sinh(q * L)
            S[:, 0, 0] = S[:, 1, 1] = 1j * kap * np.sinh(q * L) / den
            S[:, 1, 0] = S[:, 0, 1] = q / den * np.exp(1j * K * L)
            note = {"period (nm)": math.pi / K * 1e3, "peak reflectance": math.tanh(kap * L) ** 2}
        elif kind == "coupler":
            f = 10 ** (-p["loss_dB"] / 20)
            if p["kappa"] is None:
                q = lateral.coupler(g, p["gap_um"], p["gap_etch_nm"])
                e, o = run(q["even"], L), run(q["odd"], L)
                t, x = (e + o) / 2 * f, (e - o) / 2 * f
                note = {"crossing length (µm)": q["cross_um"], "power coupling": math.sin(math.pi / 2 * L / q["cross_um"]) ** 2}
            else:
                t, x = run(c, L) * math.sqrt(1 - p["kappa"]) * f, 1j * run(c, L) * math.sqrt(p["kappa"]) * f
                note = {"power coupling": p["kappa"]}
            for i, j, v in ((0, 2, t), (1, 3, t), (0, 3, x), (1, 2, x)):
                S[:, i, j] = S[:, j, i] = v
        else:                                                              # mmi12, mmi22
            two = kind == "mmi22"
            f = 10 ** (-p["loss_dB"] / 20)
            if p["ideal"]:
                L = L or 200.0
                T = np.array([[1, 1j], [1j, 1]] if two else [[1], [1]]) / math.sqrt(2) * run(c, L)[:, None, None]
            else:
                W, w = p["width_um"], g.w / 1e3
                gap = p["spacing_um"]
                if gap is None:
                    if two:
                        gap = W - w
                    else:
                        q = lateral.mmi(g, W, (0.0,), (0.0,))
                        gap = min(W - w, 0.5 * math.sqrt(0.75 * g.lam[0] * 1e-3 * q["beat_um"] / c[0]))       # half the effective width [1, App. 15]
                ends = (-gap / 2, gap / 2)
                q = lateral.mmi(g, W, ends if two else (0.0,), ends)
                L = L or lateral.mmi_length(g, q)
                T = np.einsum("ok,lk,ik->loi", q["b"], np.stack([run(v, L) for v in q["n"]], 1), q["a"])
            T = T * f
            m0 = 2 if two else 1
            S[:, m0:, :m0] = T
            S[:, :m0, m0:] = T.transpose(0, 2, 1)
            i = int(np.argmin(np.abs(d)))
            P = np.abs(T[i][:, 0]) ** 2
            note = {"length (µm)": L, "loss (dB)": -DB * math.log(P.sum()), "imbalance (dB)": DB * math.log(P[0] / P[1])}
            if not p["ideal"]:
                note["spacing (µm)"] = gap
        self.notes[p["id"]] = note
        return S

    def total(self, lam):
        S = np.zeros((len(lam), self.n, self.n), complex)
        for p in self.parts:
            i, m = self.first[p["id"]], ports(p["type"])
            try:
                S[:, i:i + m, i:i + m] = self.matrix(p, lam)
            except ValueError as e:
                raise ValueError(str(e) if str(e).startswith(p["name"]) else f"{p['name']}: {e}") from None
        return S

    def solve(self, lam, S=None):
        """Waves entering and leaving all ports for one unit of power from the laser: (a, b), arrays (len(lam), ports). S: from total."""
        lam = np.atleast_1d(np.asarray(lam, float))
        S = self.total(lam) if S is None else S
        e0 = self.first[self.laser["id"]]
        # the laser sends the wave b = 1 out of its port and takes in what returns
        src = np.zeros(self.n, complex)
        src[e0] = 1
        SC = S @ self.C
        b = np.linalg.solve(np.eye(self.n) - SC, np.broadcast_to(src[:, None], (len(lam), self.n, 1)))[..., 0]
        self._SC = SC
        return b @ self.C.T, b


def analyze(s: Structure, base=None):
    o = settings(s)
    c = Circuit(s, o, base)
    lam = c.lam + np.linspace(-0.5, 0.5, o["points"]) * o["span_nm"]
    a1, b1 = c.solve([c.lam])
    notes = dict(c.notes)
    a, b = c.solve(lam)
    gain = any(p["type"] == "amplifier" and p["gain_dB"] > 0 for p in c.parts)
    if gain:
        pick = np.linspace(0, len(lam) - 1, min(len(lam), 200)).astype(int)
        if np.abs(np.linalg.eigvals(c._SC[pick])).max() >= 1:
            c.warnings.append("A loop of this circuit has more gain than loss, so it would lase by itself. The powers shown are not valid.")
    P1a, P1b = np.abs(a1[0]) ** 2, np.abs(b1[0]) ** 2
    db = lambda x: DB * np.log(np.maximum(x, 1e-12))
    outs = []
    for p in c.parts:
        if p["type"] == "output":
            i = c.first[p["id"]]
            T = np.abs(a[:, i]) ** 2
            outs.append({"id": p["id"], "name": p["name"], "dB": db(T), "T": float(P1a[i]), "T_dB": float(db(P1a[i])), "power_mW": float(P1a[i] * c.power), "current_mA": float(P1a[i] * c.power * p["A_per_W"]), **figures(lam, T)})
    e0 = c.first[c.laser["id"]]
    left = [{"name": c.label(i), "share": float(P1b[i])} for i in c.open if i != e0 and P1b[i] > 1e-9]
    rows = []
    for p in c.parts:
        i, m = c.first[p["id"]], ports(p["type"])
        if p["type"] in ("laser", "output"):
            continue
        rows.append({"id": p["id"], "name": p["name"], "in_mW": float(P1a[i:i + m].sum() * c.power), "lost_mW": float((P1a[i:i + m].sum() - P1b[i:i + m].sum()) * c.power), "notes": notes.get(p["id"], {})})
    back = float(P1a[e0])
    total = sum(q["T"] for q in outs)
    wires = [{"mW": [float(P1b[c._port(x)] * c.power), float(P1b[c._port(y)] * c.power)]} for x, y in o["wires"]]
    unwired = e0 in c.open
    if unwired:
        c.warnings.append("The laser is not connected.")
    elif total < 1e-9:
        c.warnings.append("No light reaches an output. Check the connections.")
    if left and sum(q["share"] for q in left) > 1e-3:
        c.warnings.append("Light leaves the circuit at open ports: " + ", ".join(f"{q['name']} ({100 * q['share']:.2g}%)" for q in left) + ".")
    g = c.base_guide
    res = {"wavelength": c.lam, "power_mW": c.power, "source": c.source, "n_eff": g["n"][0], "n_g": g["ng"], "stack": c.guide.stack, "etch_nm": c.guide.etch, "out_mW": total * c.power,
           "total_dB": float(-db(total)), "back_dB": float(db(back)), "open_mW": sum(q["share"] for q in left) * c.power, "warnings": c.warnings}
    out = {"results": res, "outputs": outs, "parts": rows, "wires": wires, "open": left, "spectrum": {"wavelength": lam, "back_dB": db(np.abs(a[:, e0]) ** 2)}}
    if o["sweep"] and o["sweep"].get("part") not in (None, ""):
        out["sweep"] = sweep(s, o, c, base)
    return out


def figures(lam, T):
    """Peaks or dips that repeat: free spectral range and full width at half maximum (nm), and the contrast (dB)."""
    q = {"contrast_dB": float(DB * math.log(max(T.max(), 1e-12) / max(T.min(), 1e-12))), "fsr_nm": None, "fwhm_nm": None}
    hi, lo = T.max(), T.min()
    if hi - lo < 1e-6 * hi or hi <= 0:
        return q
    mid = (hi + lo) / 2
    dips = np.mean(T > mid) > 0.5                                         # the narrow features are the resonances
    y = (T if not dips else -T) - (mid if not dips else -mid)
    s = np.flatnonzero((y[1:] > 0) != (y[:-1] > 0))
    x = lam[s] - y[s] * (lam[s + 1] - lam[s]) / (y[s + 1] - y[s])
    up = y[s + 1] > 0
    pairs = [(x[i], x[i + 1]) for i in range(len(x) - 1) if up[i]]
    if pairs:
        q["fwhm_nm"] = float(np.median([b - a for a, b in pairs]))
    if len(pairs) > 1:
        m = [(a + b) / 2 for a, b in pairs]
        q["fsr_nm"] = float((m[-1] - m[0]) / (len(m) - 1))
    return q


def sweep(s, o, c, base, points=101):
    from .ridge import _num
    q = o["sweep"]
    p = next((p for p in o["parts"] if p["id"] == q["part"]), None)
    if p is None or q.get("param") not in PARTS[p["type"]] or q["param"] not in SWEEPS:
        return None
    k = q["param"]
    lo, hi = (_num(q.get(e), f"The {e == 'to' and 'end' or 'start'} of the sweep", *LIMITS[k]) for e in ("from", "to"))
    slow = k in ("radius_um", "gap_um") or k == "width_um"
    x = np.linspace(lo, hi, 9 if slow else points)
    S, i0, m = c.total(np.array([c.lam])), c.first[p["id"]], ports(p["type"])
    was, out = p[k], {r["id"]: [] for r in o["parts"] if r["type"] == "output"}
    try:
        for v in x:
            p[k] = float(v)
            if p["type"] == "laser":
                a, _ = c.solve([float(v)])
            else:                                                          # only the matrix of this part changes
                S[:, i0:i0 + m, i0:i0 + m] = c.matrix(p, np.array([c.lam]))
                a, _ = c.solve([c.lam], S)
            for i in out:
                out[i].append(float(np.abs(a[0, c.first[i]]) ** 2 * c.power))
    finally:
        p[k] = was
    return {"part": p["id"], "name": p["name"], "param": k, "x": x, "outputs": [{"id": i, "name": next(r["name"] for r in o["parts"] if r["id"] == i), "power_mW": v} for i, v in out.items()]}


# ---------------------------------------------------------------- example circuits
def _make(parts, wires, **k):
    keys = ("id", "type", "x", "y")
    return {**DEFAULTS, "enabled": True, "parts": [{**dict(zip(keys, p[:4])), "x": round(p[2] * 0.12) * 10, **(p[4] if len(p) > 4 else {})} for p in parts], "wires": [[[a, i], [b, j]] for a, i, b, j in wires], **k}


EXAMPLES = {
    "chain": ("Laser, amplifier, modulator", _make(
        [(1, "laser", 40, 150), (2, "guide", 180, 150, {"length_um": 200.0}), (3, "amplifier", 320, 150, {"length_um": 400.0, "gain_dB": 6.0}), (4, "modulator", 460, 150, {"length_um": 300.0, "V": 0.0}),
         (5, "guide", 600, 150, {"length_um": 300.0}), (6, "output", 740, 150)],
        [(1, 0, 2, 0), (2, 1, 3, 0), (3, 1, 4, 0), (4, 1, 5, 0), (5, 1, 6, 0)], sweep={"part": 4, "param": "V", "from": 0.0, "to": 4.0})),
    "mzm": ("Mach–Zehnder modulator", _make(
        [(1, "laser", 40, 150), (2, "mmi12", 180, 150), (3, "modulator", 340, 70, {"length_um": 800.0, "V": 0.0, "name": "Arm 1"}), (4, "modulator", 340, 230, {"length_um": 800.0, "V": 0.0, "name": "Arm 2"}),
         (5, "mmi12", 500, 150, {"flip": True}), (6, "output", 640, 150)],
        [(1, 0, 2, 0), (2, 1, 3, 0), (2, 2, 4, 0), (3, 1, 5, 1), (4, 1, 5, 2), (5, 0, 6, 0)], sweep={"part": 3, "param": "V", "from": 0.0, "to": 4.0})),
    "mzi": ("Mach–Zehnder filter", _make(
        [(1, "laser", 40, 130), (2, "mmi22", 180, 150), (3, "guide", 340, 70, {"length_um": 400.0, "name": "Long arm"}), (4, "guide", 340, 230, {"length_um": 100.0, "name": "Short arm"}),
         (5, "mmi22", 500, 150), (6, "output", 660, 90, {"name": "Output 1"}), (7, "output", 660, 210, {"name": "Output 2"})],
        [(1, 0, 2, 0), (2, 2, 3, 0), (2, 3, 4, 0), (3, 1, 5, 0), (4, 1, 5, 1), (5, 2, 6, 0), (5, 3, 7, 0)])),
    "ring": ("Ring filter, one guide", _make(
        [(1, "laser", 60, 210), (2, "coupler", 320, 190, {"length_um": 200.0, "kappa": 0.3}), (3, "bend", 480, 110, {"radius_um": 200.0, "angle_deg": 180.0, "deep": True}),
         (4, "guide", 320, 40, {"length_um": 200.0, "flip": True}), (5, "bend", 160, 110, {"radius_um": 200.0, "angle_deg": 180.0, "deep": True, "flip": True}), (6, "output", 600, 210)],
        [(1, 0, 2, 1), (2, 3, 6, 0), (2, 2, 3, 0), (3, 1, 4, 0), (4, 1, 5, 1), (5, 0, 2, 0)], span_nm=3.0)),
    "adddrop": ("Ring filter, two guides", _make(
        [(1, "laser", 40, 290), (2, "coupler", 320, 270, {"length_um": 200.0, "kappa": 0.2, "name": "Lower coupler"}), (3, "bend", 480, 165, {"radius_um": 200.0, "angle_deg": 180.0, "deep": True}),
         (4, "coupler", 320, 60, {"length_um": 200.0, "kappa": 0.2, "flip": True, "name": "Upper coupler"}), (5, "bend", 160, 165, {"radius_um": 200.0, "angle_deg": 180.0, "deep": True, "flip": True}),
         (6, "output", 620, 290, {"name": "Through"}), (7, "output", 40, 40, {"name": "Drop", "flip": True})],
        [(1, 0, 2, 1), (2, 3, 6, 0), (2, 2, 3, 0), (3, 1, 4, 1), (4, 3, 5, 1), (5, 0, 2, 0), (4, 2, 7, 0)], span_nm=3.0)),
}
