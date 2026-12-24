"""Heat flow in the cross-section of a ridge or buried-heterostructure laser, mounted p-side up or p-side down.

The steady heat equation div(k grad T) = -q is solved with bilinear finite elements on cells that follow the side walls, so every
material interface lies on cell edges. Nothing varies along the cavity. All the heat is released evenly in the pumped wells. The
far face of the submount (of the solder or the chip, when there is none) is the heat sink; every other face is insulated. Settings
(structure.ridge["heat"], thicknesses and widths in um):

    enabled, mount ("n" = p-side up | "p" = p-side down), substrate_um, chip_um (width), solder {material, thickness_um},
    fill_sides (p-side down: solder fills the space beside the ridge), submount {material, thickness_um, width_um},
    extra_K_per_W (heat sink and package), sink_C (None = the design's temperature), conductivity {material: W/(m K)} overrides,
    current_mA (None = twice the threshold), voltage_V (None = photon energy / q), series_ohm, T0_K, T1_K (None = no change)

continuous() gives the output power with self-heating. The threshold grows as exp(dT/T0) and the slope efficiency falls as
exp(-dT/T1), Coldren et al. (2012), Ch. 2; dT = R_th (I V - P) is solved at each current.
"""
from __future__ import annotations

import math

import numpy as np

from .structure import Structure

DEFAULTS = {"enabled": False, "mount": "n", "substrate_um": 100.0, "chip_um": 300.0, "solder": {"material": "AuSn", "thickness_um": 3.0}, "fill_sides": True,
            "submount": {"material": "AlN_ceramic", "thickness_um": 0.0, "width_um": None}, "extra_K_per_W": 0.0, "sink_C": None, "conductivity": {},
            "current_mA": None, "voltage_V": None, "series_ohm": 0.0, "T0_K": None, "T1_K": None}
AIR = 0.026

REFS = {
    "adachi": "S. Adachi, J. Appl. Phys. 54, 1844 (1983); interpolation of thermal resistivities with bowing",
    "jaffe": "G. R. Jaffe et al., ACS Appl. Mater. Interfaces 11, 11970 (2019), with the interpolation of Adachi (1983)",
    "afromowitz": "M. A. Afromowitz, J. Appl. Phys. 44, 1292 (1973)",
    "nakwaski": "W. Nakwaski and W. Both, Opt. Appl. 20, 125 (1990), Table 1",
    "martin": "O. J. F. Martin, G.-L. Bona, P. Wolf, IEEE J. Quantum Electron. 28, 2582 (1992)",
    "kuc": "M. Kuc and R. P. Sarzala, Opt. Appl. 39, 663 (2009)",
    "sarzala": "R. P. Sarzala et al., Opto-Electron. Rev. 11, 65 (2003)",
    "assumed": "Assumed value; no source found",
}

# solders and submounts: not optical materials, so they are listed here only. W/(m K)
MOUNTS = {"AuSn": ("AuSn solder", 57.0, "martin"), "In": ("In solder", 87.0, "nakwaski"), "PbSn": ("PbSn solder", 42.0, "martin"),
          "Cu": ("Copper", 400.0, "nakwaski"), "CuW": ("CuW", 240.0, "martin"), "Si": ("Silicon", 135.0, "nakwaski"),
          "Diamond_HS": ("Diamond", 1120.0, "kuc"), "AlN_ceramic": ("AlN ceramic", 170.0, "assumed")}
_FIXED = {"GaN": (180.0, "kuc"), "GaN_Miyoshi": (180.0, "kuc"), "Au": (318.0, "nakwaski"), "Ti": (22.0, "nakwaski"), "Pt": (73.0, "nakwaski"),
          "Pd": (72.0, "sarzala"), "SiO2": (1.0, "nakwaski"), "Al2O3": (20.0, "nakwaski"), "Diamond": (1120.0, "kuc"),
          "AlGaInP": (6.0, "martin"), "AlGaInP_Adachi": (6.0, "martin"), "Air": (AIR, "assumed")}
_GUESS = {"AlN": 200.0, "AlInN": 5.0, "AlInN_Miyoshi": 5.0, "AlGaAsSb": 5.0, "Ag": 420.0, "Cr": 90.0, "SiC_4H": 370.0, "Sapphire_c": 35.0, "ITO": 5.0, "Si3N4": 2.0, "Generic": 10.0}


def _iii_v(al, ga, inn, as_, p):
    """W/(m K) of (Al,Ga,In)(As,P). Resistivities of the binaries and bowings in cm K/W. The Al-In
    bowing returns the 2.24 W/(m K) that Jaffe et al. measured for InAlAs on InP; they found 4.57 for InGaAs, which is 4.8 here."""
    W = {("al", "as"): 1.1, ("al", "p"): 1.11, ("ga", "as"): 2.27, ("ga", "p"): 1.30, ("in", "as"): 3.70, ("in", "p"): 1.47}
    III, V = {"al": al, "ga": ga, "in": inn}, {"as": as_, "p": p}
    w = sum(III[a] * V[b] * r for (a, b), r in W.items())
    return 100 / (w + 30 * al * ga + 72 * inn * ga + 169 * inn * al + 25 * as_ * p)


def conductivity(material, x=0.0, y=0.0):
    """(W/(m K) near 300 K, source key) of a material of the optical list, a solder or a submount."""
    x, y = float(x or 0), float(y or 0)
    if material in MOUNTS:
        return MOUNTS[material][1:]
    if material in _FIXED:
        return _FIXED[material]
    if material in ("AlGaAs", "AlGaAs_Gehrsitz"):
        return 100 / (2.27 + 28.83 * x - 30 * x * x), "afromowitz"
    if material == "InP":
        return 68.0, "nakwaski"
    if material == "InGaAs":
        return _iii_v(0, 1 - x, x, 1, 0), "adachi"
    if material == "InGaAsP":                                       # lattice matched to InP; its x is the As fraction
        return _iii_v(0, 0.47 * x, 1 - 0.47 * x, x, 1 - x), "adachi"
    if material == "InGaAsP_xy":
        return _iii_v(0, x, 1 - x, y, 1 - y), "adachi"
    if material == "InAlGaAs":
        return _iii_v(0.48 * x, 0.47 * (1 - x), 1 - 0.48 * x - 0.47 * (1 - x), 1, 0), "jaffe"
    if material == "AlGaN":
        return 1 / ((1 - x) / 180 + x / 200 + 0.1 * x * (1 - x)), "kuc"
    if material == "InGaN":
        return 1 / ((1 - x) / 180 + x / 45 + 0.6 * x * (1 - x)), "kuc"
    return _GUESS.get(material, 1.0), "assumed"


def settings(s: Structure):
    from .ridge import _num
    o = {**DEFAULTS, **((s.ridge or {}).get("heat") or {})}
    for k in ("solder", "submount"):
        o[k] = {**DEFAULTS[k], **(o[k] or {})}
    if o["mount"] not in ("n", "p"):
        raise ValueError("The mounting must be p-side up or p-side down.")
    o["substrate_um"] = _num(o["substrate_um"], "The substrate thickness", 0, strict=True)
    o["chip_um"] = _num(o["chip_um"], "The chip width", 0, strict=True)
    o["solder"]["thickness_um"] = _num(o["solder"]["thickness_um"] or 0, "The solder thickness", 0)
    m = o["submount"]
    m["thickness_um"] = _num(m["thickness_um"] or 0, "The submount thickness", 0)
    m["width_um"] = o["chip_um"] if m["width_um"] in (None, "") else _num(m["width_um"], "The submount width", 0, strict=True)
    if m["thickness_um"] and m["width_um"] < o["chip_um"]:
        raise ValueError("The submount must be at least as wide as the chip.")
    o["extra_K_per_W"] = _num(o["extra_K_per_W"] or 0, "The thermal resistance of the package", 0)
    o["conductivity"] = {k: _num(v, "A thermal conductivity", 0, strict=True) for k, v in (o["conductivity"] or {}).items() if v not in (None, "")}
    return o


def _steps(a, b, step):
    """Points after a, up to b, with the local spacing step(z)."""
    p = [a]
    while p[-1] < b - 1e-9:
        h = step(p[-1])
        h = 0.5 * (h + step(min(p[-1] + h, b)))
        p.append(min(p[-1] + h, b))
    if len(p) > 2 and p[-1] - p[-2] < 0.5 * (p[-2] - p[-3]):
        del p[-2]
    return p[1:]


class CrossSection:
    """Mesh and conductivities, in nm and W/(m K). Same coordinates as ridge.Ridge: z = 0 at the surface, z up, whatever the mounting."""

    def __init__(self, s: Structure, refine=1.0):
        from .ridge import Ridge
        self.g = g = Ridge(s)
        self.o = o = settings(s)
        self.p_down = o["mount"] == "p"
        chip = 500.0 * o["chip_um"]                                 # half width
        first = max(g.iface[j] for j, f in enumerate(g.flat) if f.layer.is_active)
        last = min(g.iface[j + 1] for j, f in enumerate(g.flat) if f.layer.is_active)
        K, ctop = len(g.films), float(g.c[-1])
        base = min(-g.epi, -g.etch if g.buried else 0.0) - 1000 * o["substrate_um"]
        ts, tm = 1000 * o["solder"]["thickness_um"], 1000 * o["submount"]["thickness_um"]
        self.solder, self.sub = o["solder"]["material"], o["submount"]["material"]
        self.box = {"chip": chip, "base": base, "top": ctop}
        lo, hi = (base, ctop + ts + tm) if self.p_down else (base - ts - tm, ctop)
        mount = [ctop + ts, hi] if self.p_down else [base - ts, lo]
        zf = -g.etch
        lev = np.concatenate([g.iface, [zf, lo, hi, base], mount, g.c, [-g.cover] + [b for _, b, _ in g.fills] if g.buried else zf + g.c,
                              (g.c[1:-1] - g.c[1]) if g.opening else []])
        lev = np.unique(np.round(lev, 6))
        lev = lev[np.concatenate([[True], np.diff(lev) > 0.02])]
        w = min(g.w_top, 5000.0)
        near = lambda z: min(max(last - z, z - first, 0.0), abs(z - zf) + 0.3 * w)
        step = lambda z: (w / 16 + 0.22 * near(z)) / refine
        z = [lev[0]]
        for a, b in zip(lev[:-1], lev[1:]):
            z += _steps(a, b, step)
        self.z = z = np.array(z)
        # columns: fractions of the ridge, film faces, then the field out to the chip's edge and the submount beyond it
        half = g.w_top / 2
        inner = [0.0]
        while inner[-1] < half - 1e-9:                                # finest at the wall
            inner.append(min(inner[-1] + (w / 40 + 0.2 * (half - inner[-1])) / refine, half))
        if len(inner) > 3 and inner[-1] - inner[-2] < 0.4 * (inner[-2] - inner[-3]):
            del inner[-2]
        inner = np.array(inner)
        fr = g.opening / g.w_top if g.opening else 1.0
        if 0 < fr < 1 - 1e-6:
            inner = np.unique(np.append(inner[(np.abs(inner - fr * half) > w / 100) | (inner == 0) | (inner == half)], fr * half))
        inner = inner / half
        film = [(k + 1, c) for k in (range(0) if g.buried else range(K)) for c in np.linspace(g.c[k], g.c[k + 1], 3)[1:]]
        room = chip - max(g.floor_width, g.w_top) / 2 - sum(1 / v for v in g.sin) * ctop
        if room < 1000:
            raise ValueError(f"The chip ({o['chip_um']:g} um wide) must be wider than the ridge and its metal.")
        far = [0.0]
        while far[-1] < room:
            far.append(far[-1] + (w / 40 + 0.25 * far[-1]) / refine)
        far = np.array(far[1:]) / far[-1]
        edge = 500 * o["submount"]["width_um"] if tm else chip
        out = [chip]
        while out[-1] < edge - 1e-6:
            out.append(min(out[-1] + (0.05 * chip + 0.4 * (out[-1] - chip)) / refine, edge))
        beyond = np.array(out[1:])

        def side(sd, zz):
            sg = -1 if sd == 0 else 1
            x0 = sg * g.wall(sd, zz)
            f = np.array([x0 + c / g.sin[sd] for _, c in film])
            q = f[-1] if len(f) else x0
            return np.concatenate([f, q + far * (chip - q), beyond])
        X = []
        for zz in z:
            xl, xr = g.wall(0, zz), g.wall(1, zz)
            mid = 0.5 * (xl + xr)
            row = inner * (xr - mid) + mid if g.symmetric else np.concatenate([-inner[:0:-1], inner]) * (xr - xl) / 2 + mid
            row = np.concatenate([row, side(1, zz)])
            if not g.symmetric:
                row = np.concatenate([-side(0, zz)[::-1], row])
            X.append(row)
        self.x = np.array(X)
        ni, lat = len(inner) - 1, [k for k, _ in film] + [K + 1] * len(far) + [K + 2] * len(beyond)
        lat = np.array([0] * ni + lat if g.symmetric else lat[::-1] + [0] * (2 * ni) + lat)
        xc = 0.5 * (inner[1:] + inner[:-1])
        op = np.zeros(len(lat), bool)
        if g.opening:
            i0 = 0 if g.symmetric else len(lat) // 2 - ni
            op[i0:i0 + (ni if g.symmetric else 2 * ni)] = (xc if g.symmetric else np.concatenate([xc[::-1], xc])) < fr
        self._fill(z, lat, op, ctop, base, K)

    def _fill(self, z, lat, op, ctop, base, K):
        """Conductivity and pumping of each cell, and the list of what is in the drawing."""
        g, own = self.g, self.o["conductivity"]
        self.used = {}

        def k(name, material, x=0.0, y=0.0):
            v, src = conductivity(material, x, y)
            key = f"Generic: {name}" if material == "Generic" else material      # a fixed index says nothing about the material
            if key in own:
                v, src = own[key], "entered"
            self.used.setdefault((name, key), (v, src))
            return v
        layers = [k(f.src.name, f.layer.material, f.layer.x, f.layer.y) for f in g.flat] + [k(g.s.substrate.name, g.s.substrate.material, g.s.substrate.x, g.s.substrate.y)]
        fills = [k(L.name, L.material) for _, _, L in g.fills]
        films = [k(f["material"], f["material"], f.get("x"), f.get("y")) for f in g.films]
        solder = k("Solder", self.solder)
        sub = k("Submount", self.sub) if self.o["submount"]["thickness_um"] else solder
        ts = 1000 * self.o["solder"]["thickness_um"]
        gap = solder if self.p_down and self.o["fill_sides"] and ts else AIR
        zc = 0.5 * (z[1:] + z[:-1])
        C, Q = np.zeros((len(zc), len(lat))), np.zeros((len(zc), len(lat)))
        active = [f.layer.is_active for f in g.flat] + [False]
        for i, v in enumerate(zc):
            j = int(np.clip(np.searchsorted(-g.iface, -v, "right") - 1, 0, len(g.flat)))
            for m, zone in enumerate(lat):
                if v > ctop or v < base:                               # the mount: solder under the chip only
                    d = v - ctop if v > ctop else base - v
                    C[i, m] = (solder if zone <= K + 1 else AIR) if d < ts else sub
                    continue
                if zone == K + 2:
                    C[i, m] = AIR
                    continue
                f = g.film_index(int(zone), v)
                if op[m] and 0 < v < ctop:
                    f = g.in_opening(v)
                if f == 0:
                    reg = next((q for q, (a, b, _) in zip(fills, g.fills) if a < v < b), None) if zone else None
                    C[i, m] = layers[j] if reg is None else reg
                    Q[i, m] = 1.0 if reg is None and active[j] and (v < -g.etch or not g.buried) and zone == 0 or (g.buried and zone == 0 and active[j]) else 0.0
                else:
                    C[i, m] = films[f - 1] if f <= K else gap
        self.C, self.Q = C, Q

    def solve(self):
        """Temperature (K) for 1 W per metre of cavity, at the nodes, and the mean over the heated wells."""
        nz, nx = self.x.shape
        X, Z = self.x, np.repeat(self.z[:, None], nx, 1)
        idx = np.arange(nz * nx).reshape(nz, nx)
        corner = [(0, 0), (0, 1), (1, 1), (1, 0)]
        xe = np.stack([X[a:nz - 1 + a, b:nx - 1 + b] for a, b in corner], -1)
        ze = np.stack([Z[a:nz - 1 + a, b:nx - 1 + b] for a, b in corner], -1)
        se, te = np.array([-1, 1, 1, -1.0]), np.array([-1, -1, 1, 1.0])
        Ke, load = np.zeros(xe.shape + (4,)), np.zeros(xe.shape)
        for s in (-1, 1):
            for t in (-1, 1):
                s_, t_ = s / math.sqrt(3), t / math.sqrt(3)
                N = 0.25 * (1 + se * s_) * (1 + te * t_)
                ds, dt = 0.25 * se * (1 + te * t_), 0.25 * te * (1 + se * s_)
                a, b, c, d = xe @ ds, ze @ ds, xe @ dt, ze @ dt
                J = a * d - b * c
                gx = (d[..., None] * ds - b[..., None] * dt) / J[..., None]
                gz = (a[..., None] * dt - c[..., None] * ds) / J[..., None]
                Ke += (self.C * J)[..., None, None] * (gx[..., :, None] * gx[..., None, :] + gz[..., :, None] * gz[..., None, :])
                load += (self.Q * J)[..., None] * N
        heat = load.sum()
        if not heat > 0:
            raise ValueError("No pumped wells were found to heat.")
        # block-tridiagonal system, one block per row of nodes
        D, U, rhs = np.zeros((nz, nx, nx)), np.zeros((nz - 1, nx, nx)), np.zeros((nz, nx))
        rz, cx = np.meshgrid(np.arange(nz - 1), np.arange(nx - 1), indexing="ij")
        for i, (a, b) in enumerate(corner):
            np.add.at(rhs, (rz + a, cx + b), load[..., i])
            for j, (c, d) in enumerate(corner):
                if a == c:
                    np.add.at(D, (rz + a, cx + b, cx + d), Ke[..., i, j])
                elif a == 0:
                    np.add.at(U, (rz, cx + b, cx + d), Ke[..., i, j])
        rhs /= heat * (2 if self.g.symmetric else 1)
        hot = load / heat
        # the heat sink is T = 0 on the first or last row, which drops out
        rows = range(1, nz) if not self.p_down else range(nz - 2, -1, -1)
        T, S, y, prev = np.zeros((nz, nx)), {}, {}, None
        order = list(rows)[::-1]                                    # start at the insulated end
        for r in order:
            A, f = D[r].copy(), rhs[r].copy()
            if prev is not None:
                B = U[prev] if prev < r else U[r].T                   # couples prev (row) to r (column)
                A -= B.T @ S[prev]
                f -= B.T @ y[prev]
            nxt = r - 1 if not self.p_down else r + 1
            Bn = U[r] if nxt > r else U[nxt].T
            sol = np.linalg.solve(A, np.column_stack([Bn, f]))
            S[r], y[r], prev = sol[:, :-1], sol[:, -1], r
        for r in order[::-1]:
            nxt = r - 1 if not self.p_down else r + 1
            T[r] = y[r] - S[r] @ T[nxt]
        te_ = np.stack([T[a:nz - 1 + a, b:nx - 1 + b] for a, b in corner], -1)
        self.T = T
        self.mean = float(np.sum(te_ * hot))
        self.peak = float(te_[self.Q > 0].max())
        self.idx = idx
        # flux into the sink, to check the balance: the reaction of the row that was dropped
        r0, r1 = (nz - 1, nz - 2) if self.p_down else (0, 1)
        self.flux = -float(np.sum((U[r1].T if self.p_down else U[0]) @ T[r1])) * (2 if self.g.symmetric else 1)
        return self

    def sample(self, xs, zs):
        """T per W/m on a grid; NaN beyond the chip beside the mount."""
        out = np.empty((len(zs), len(xs)))
        for i, v in enumerate(zs):
            r = int(np.clip(np.searchsorted(self.z, v) - 1, 0, len(self.z) - 2))
            t = np.clip((v - self.z[r]) / (self.z[r + 1] - self.z[r]), 0, 1)
            a = np.abs(xs) if self.g.symmetric else xs
            out[i] = np.interp(a, (1 - t) * self.x[r] + t * self.x[r + 1], (1 - t) * self.T[r] + t * self.T[r + 1])
        return out


def continuous(I_th, slope, R, volt, ohm=0.0, T0=None, T1=None, offset=0.0, currents=None):
    """Output power with self-heating: lists I (mA), P (mW), dT (K, wells above the heat sink) and P0 (mW, without heating).
    I_th in mA and slope in W/A (both facets) hold at the design's temperature; offset = heat sink minus that temperature (K).
    Of several solutions the coolest one is taken, which is where a laser arrives when its current is raised slowly."""
    fa = lambda t: np.exp((t + offset) / T0) if T0 else np.ones_like(t)
    fb = lambda t: np.exp(-(t + offset) / T1) if T1 else np.ones_like(t)

    def at(I):
        I = np.asarray(I, float) * 1e-3
        elec = I * (volt + I * ohm)
        t = (R * elec)[:, None] * np.linspace(0, 1, 1501)
        light = lambda v: slope * np.maximum(I[:, None] - I_th * 1e-3 * fa(v), 0) * fb(v)
        f = t - R * np.maximum(elec[:, None] - light(t), 0)
        j = np.argmax(f >= 0, 1)
        r = np.arange(len(I))
        i = np.maximum(j - 1, 0)
        f0, f1 = f[r, i], f[r, j]
        w = np.where(f1 > f0, -f0 / np.where(f1 > f0, f1 - f0, 1), 0)
        dT = t[r, i] + np.clip(w, 0, 1) * (t[r, j] - t[r, i])
        return light(dT[:, None])[:, 0], dT
    if currents is None:
        top = 4 * I_th
        while top < 40 * I_th:                                        # until the power has rolled over
            I = np.linspace(0, top, 121)
            P, _ = at(I)
            if P.max() > 0 and P[-1] < 0.6 * P.max() or P.max() <= 0 and top > 10 * I_th:
                break
            top *= 1.3
        else:
            top = 10 * I_th
        currents = np.linspace(0, top, 241)
    I = np.asarray(currents, float)
    P, dT = at(I)
    P0 = slope * np.maximum(I - I_th, 0)
    return {"I": I, "P": 1000 * P, "dT": dT, "P0": P0}


def analyze(s: Structure, laser=None, grid=141):
    """Thermal resistance, temperature maps and, given laser = {I_th_mA, slope_W_per_A} from the two-dimensional mode, the
    continuous-wave output power."""
    from .ridge import _num
    c = CrossSection(s, 1.5).solve()
    o, g = c.o, c.g
    L = _num((s.cavity or {}).get("length_um") or 500.0, "The cavity length", 0, strict=True) * 1e-6
    extra = o["extra_K_per_W"]
    out = {"R_chip": c.mean / L, "R_extra": extra, "R_th": c.mean / L + extra, "R_peak": c.peak / L + extra, "mount": o["mount"], "length_um": L * 1e6,
           "pumped_um": g.pumped_width() / 1000, "sink_C": s.temperature if o["sink_C"] in (None, "") else _num(o["sink_C"], "The heat sink temperature", -273),
           "materials": [{"name": n, "material": m, "k": v, "source": "Entered by the user" if q == "entered" else REFS[q], "assumed": q == "assumed" and m != "Air", "entered": q == "entered"}
                         for (n, m), (v, q) in c.used.items()], "warnings": list(g.notes)}
    guess = sorted({r["material"] for r in out["materials"] if r["assumed"]})
    if guess:
        out["warnings"].append(f"No published thermal conductivity is built in for {', '.join(MOUNTS[m][0] if m in MOUNTS else m for m in guess)}. The assumed values are marked in the table; enter your own.")
    if c.p_down and not o["solder"]["thickness_um"]:
        out["warnings"].append("Without solder, only the ridge's outermost metal touches the heat sink; the space beside the ridge is air.")
    if g.spread:
        out["warnings"].append("All heat is released in the wells under the ridge. The heat from current beside the ridge is not spread out, so the temperature rise is slightly too high.")
    if laser and laser.get("I_th_mA") and laser.get("slope_W_per_A"):
        pos = lambda key, name: None if o[key] in (None, "") else _num(o[key], name, 0, strict=True)
        T0, T1 = pos("T0_K", "T0"), pos("T1_K", "T1")
        volt = pos("voltage_V", "The diode voltage") or 1239.84 / float(s.design_wavelength)
        ohm = _num(o["series_ohm"] or 0, "The series resistance", 0)
        args = (laser["I_th_mA"], laser["slope_W_per_A"], out["R_th"], volt, ohm, T0, T1, out["sink_C"] - s.temperature)
        cw = continuous(*args)
        k = int(np.argmax(cw["P"]))
        Iop = pos("current_mA", "The current") or 2 * laser["I_th_mA"]
        q = continuous(*args, currents=[Iop])
        P, dT = float(q["P"][0]), float(q["dT"][0])
        elec = Iop * (volt + Iop * 1e-3 * ohm)                        # mW
        lasing = np.flatnonzero(cw["P"] > 0)
        out["cw"] = {**cw, "voltage_V": volt, "rolls_over": bool(0 < k < len(cw["I"]) - 1), "I_max_mA": cw["I"][k], "P_max_mW": cw["P"][k],
                     "I_th_mA": float(cw["I"][lasing[0]]) if len(lasing) else None}
        out["op"] = {"I_mA": Iop, "P_mW": P, "dT": dT, "T_well_C": out["sink_C"] + dT, "heat_mW": elec - P, "wall_plug": P / elec}
        if not (T0 and T1):
            out["warnings"].append("T0 or T1 is blank, so the threshold or the slope does not change with temperature and the output power is too high.")
        if not ohm:
            out["warnings"].append("The series resistance is zero, so the heat from it is missing.")
        if not len(lasing):
            out["warnings"].append("With this heating the laser does not reach threshold in continuous operation.")
    b = c.box
    zb, zt = float(c.z[0]), float(c.z[-1])
    hw = float(c.x[0].max())
    near = min(max(1.5 * max(g.w_top, g.floor_width) + 2000, 6000), b["chip"])
    zn = (max(-g.etch - near, zb), min(g.c[-1] + (3000 if c.p_down else 0), zt))
    view = lambda xs, zs: {"x": xs, "z": zs, "T": c.sample(xs, zs) / L}
    out["maps"] = {"near": view(np.linspace(-near, near, grid), np.linspace(*zn, grid)), "all": view(np.linspace(-hw, hw, grid), np.linspace(zb, zt, grid))}
    out["box"] = {**b, "half": hw, "solder": 1000 * o["solder"]["thickness_um"]}
    return out
