"""DBR lasers (dbr.py) against Coldren's worked examples, an exact period-by-period calculation and a published laser."""
import json
import math
from pathlib import Path

import numpy as np
import pytest

from eel_sim import api, dbr, design
from eel_sim.structure import Structure

EX = Path(__file__).resolve().parents[1] / "examples"
UM = 1e-4


def laser(lam=1550.0, **p):
    q = dict(L=300 * UM, Lf=0.0, Lp=0.0, Lr=100 * UM, kappa=50.0, ng=3.8, ngp=3.8, alpha=0.0, tune=0.0, T=1.0, R1=0.32, R2=0.0, ph1=0.0, ph2=0.0, comb=0.0, kB=2 * math.pi / (lam * 1e-7))
    return dbr.Dbr(**{**q, **p})


def wl(k):
    return 2 * math.pi / k * 1e7


def template(name="inp_1550nm_7qw_offset_ucsb2006"):
    return design.from_file(json.loads((EX / f"{name}.eel.json").read_text("utf-8")))


def test_two_facets_are_a_fabry_perot_laser():
    """Without a grating the same equations give ln(1/(r1 r2)) and lam^2 / (2 ng L)."""
    d = laser(kappa=0.0, R2=0.32, L=200 * UM)
    m = sorted(d.modes(count=99), key=lambda v: v[0])
    assert m[0][1] == pytest.approx(math.log(1 / 0.32), rel=1e-6)
    i = min(range(len(m)), key=lambda j: abs(m[j][0] - d.kB))
    assert wl(m[i][0]) - wl(m[i + 1][0]) == pytest.approx(1550 ** 2 / (2 * 3.8 * 300e3), rel=2e-3)


def test_grating_reflection_and_penetration():
    """Coldren Eqs. 3.59 and 3.63: |r| = tanh(kappa L), L_eff = tanh(kappa L) / (2 kappa)."""
    d = laser(kappa=120.0)
    k = d.kB + np.array([-1e-3, 0, 1e-3])
    r, t = d.side(k, 2)
    assert abs(r[1]) == pytest.approx(math.tanh(1.2)) and abs(r[1]) ** 2 + abs(t[1]) ** 2 == pytest.approx(1)
    assert -np.diff(np.angle(r)).mean() / 1e-3 / (2 * 3.8) == pytest.approx(math.tanh(1.2) / 240, rel=1e-5)


def test_coldren_three_section_laser():
    """Example 3.5: 300 um gain (15 cm^-1), 100 um phase (5 cm^-1), 100 um grating with |r|^2 = 0.2 and |t|^2 = 0.7, cleaved facet. The book:
    0.236 and 0.307 through the two ends, 0.702 nm between modes. The grating strength and loss below give its r and t."""
    d = laser(Lp=0.0, kappa=51.25, alpha=11.4)
    r, t = d.side(np.array([d.kB]), 2)
    assert abs(r[0]) ** 2 == pytest.approx(0.2, abs=1e-3) and abs(t[0]) ** 2 == pytest.approx(0.7, abs=1e-3)
    phase = math.exp(-5 * 100 * UM / 2)                                    # the phase section has its own loss: lump it in the joint
    d = laser(Lp=100 * UM, kappa=51.25, alpha=5.0)
    m = d.modes()
    assert abs(wl(m[1][0]) - wl(m[0][0])) == pytest.approx(0.702, abs=0.01)
    d = laser(kappa=51.25, alpha=11.4, T=phase ** 2)
    out = 0.8 * np.array(d.output(d.modes()[0], 15.0))
    assert out == pytest.approx([0.236, 0.307], rel=0.03)


def test_coldren_two_section_laser():
    """Example 8.1: kappa 107 cm^-1, 113 um grating (70% reflection), 749.9 um gain section, modes 50 GHz apart; facet of 32%, loss of 10 cm^-1 everywhere,
    modal gain times length 19.48 cm^-1 x 789 um."""
    d = laser(L=749.9 * UM, Lr=113 * UM, kappa=107.0, alpha=10.0)
    m = d.modes()
    assert abs(m[1][0] - m[0][0]) * 2.99792458e10 / (2 * math.pi) == pytest.approx(50e9, rel=0.01)
    assert m[0][1] + 10 * d.L == pytest.approx(19.48 * 789 * UM, rel=0.01)


def test_light_is_conserved():
    for p in (dict(alpha=0.0), dict(alpha=0.0, Lf=60 * UM, Lp=80 * UM, R1=0.1, R2=0.3, ph1=1.0, ph2=2.0, comb=1.3)):
        d = laser(**p)
        for m in d.modes(count=3):
            g = m[1] / d.L
            assert sum(d.output(m, 9.0)) == pytest.approx(g / (g + 9.0), rel=1e-6)


@pytest.mark.parametrize("sampled", [False, True])
def test_against_every_period(sampled):
    """Transfer matrices through each index step of a laser with a front grating, a phase section and a lossy rear grating; then with sampled
    gratings whose plain pieces have the index of the crests."""
    n, dn, lam0, a_p = 3.2, 0.02, 1550.0, 12e-7
    half = lam0 / (2 * n)
    Nf, Ng, Np, Nr = (6 * 100 + 25, 500, 160, 9 * 90 + 30) if sampled else (120, 500, 160, 300)
    cells = []                                                             # (nm, index step, gain section?); a grating's crest faces the gain section
    crest = [(half / 4, dn / 2, False), (half / 2, -dn / 2, False), (half / 4, dn / 2, False)]
    plain = lambda n: [(n * half, dn / 2, False)]
    front = (crest * 25 + plain(75)) * 6 + crest * 25 if sampled else crest * Nf
    rear = (crest * 30 + plain(60)) * 9 + crest * 30 if sampled else crest * Nr
    cells += front + [(Ng * half, 0.0, True), (Np * half, 0.0, False)] + rear

    def miss(lam, a):
        k0 = 2 * np.pi / lam
        E, H = 1.0 + 0j, -1.0 + 0j                                        # air at facet 1
        for d, step, active in cells:
            m = n + step - 1j * (a if active else -a_p) / (2 * k0)
            c, s = np.cos(m * k0 * d), 1j * np.sin(m * k0 * d)
            E, H = c * E + s / m * H, s * m * E + c * H
        return (H - n * E) / abs(H + n * E)                              # rear end in glass of index n
    r = (n - 1) / (n + 1)
    las = laser(L=Ng * half * 1e-7, Lf=Nf * half * 1e-7, Lp=Np * half * 1e-7, Lr=Nr * half * 1e-7, kappa=2 * dn / (lam0 * 1e-7), ng=n, ngp=n, alpha=a_p * 1e7, R1=r * r,
                **(dict(sf=(7, 25 * half * 1e-7, 100 * half * 1e-7), sr=(10, 30 * half * 1e-7, 90 * half * 1e-7), blank=dn / 2) if sampled else {}))
    las.zero = 0.0                                                         # every length is a whole number of half waves
    for k, g in las.modes(count=3):
        x = np.array([wl(k), g / las.L * 1e-7])
        x0, scale = x.copy(), np.array([1e-3, 1e-9])
        for _ in range(12):
            f = miss(*x)
            J = np.array([(miss(*(x + scale * e)) - miss(*(x - scale * e))) / 2 for e in np.eye(2)])
            x = x + scale * np.linalg.solve(np.array([J.real, J.imag]), -np.array([f.real, f.imag]))
        assert abs(miss(*x)) < 1e-7
        assert x[1] == pytest.approx(x0[1], rel=0.02) and x[0] == pytest.approx(x0[0], abs=0.03)


def mirror(bursts, burst, sample):
    return (bursts, burst * UM, sample * UM), ((bursts - 1) * sample + burst) * UM


def test_coldren_sampled_mirror():
    """Example 8.2: kappa 300 cm^-1, ten 5 um bursts every 50 um: 0.819 without loss, 0.714 with 5 cm^-1, peaks 6.32 nm apart. The book's 2.76 nm for
    the width of a peak puts the penetration depth into Eq. 3.57; the exact width, the one of test_against_every_period, is 0.9 nm."""
    sr, Lr = mirror(10, 5, 50)
    for alpha, R in ((0.0, 0.819), (5.0, 0.714)):
        d = laser(sr=sr, Lr=Lr, kappa=300.0, alpha=alpha)
        k = 2 * np.pi / (np.linspace(1540, 1560, 8001) * 1e-7)
        r = np.abs(d.side(k, 2)[0]) ** 2
        i = [j for j in range(1, 8000) if r[j] > max(r[j - 1], r[j + 1], 0.4)]
        assert max(r) == pytest.approx(R, abs=0.008) and np.diff(wl(k[i])).mean() == pytest.approx(6.32, abs=0.02)
        assert np.sum(np.abs(wl(k) - 1550)[r > max(r) / 2] < 2) * 0.0025 == pytest.approx(0.92, abs=0.04)


def test_coldren_sgdbr_laser():
    """Example 8.3: |r| 0.422 without loss, modal gain x length 24.40 cm^-1 x 754.5 um, efficiency 0.37 of 0.7, modes 0.4 nm apart, threshold 33.6 mA."""
    (sf, Lf), (sr, Lr) = mirror(3, 5, 40), mirror(10, 5, 50)
    d = laser(L=500 * UM, Lp=75 * UM, sf=sf, Lf=Lf, sr=sr, Lr=Lr, kappa=300.0, alpha=5.0, R1=0.0)
    assert abs(laser(sf=sf, Lf=Lf, sr=sr, Lr=Lr, kappa=300.0, R1=0.0).side(np.array([d.kB]), 1)[0][0]) == pytest.approx(0.422, abs=0.001)
    m = d.modes()
    G = m[0][1] / d.L + 15
    assert G * 500 == pytest.approx(24.40 * 754.5, rel=0.01) and 0.7 * sum(d.output(m[0], 15.0)) == pytest.approx(0.37, abs=0.015)
    assert abs(wl(m[1][0]) - wl(m[0][0])) == pytest.approx(0.4, abs=0.02)
    assert 7 * 3 * 500e-8 / 0.7 * 60 * math.exp(G / 0.043 / 650) * 1e3 == pytest.approx(33.6, rel=0.02)


def test_published_sgdbr_laser():
    """Verrinder et al., ISLC 2021, WA2.2 (1033 nm, GaAs): 332 um front mirror with a 33.163 um period and 1.56 um bursts, 446 um back mirror with
    29.728 um and 3.12 um, kappa 490 cm^-1. Reflection peaks read from their calculated Fig. 1(c); measured laser wavelengths from Fig. 2(b), where
    the current in the front mirror steps the laser from one peak of the back mirror to the next. Group index 3.65 from the spacing of the peaks in
    Fig. 1(c); the loss, 2 cm^-1, is not given and was chosen to match the highest peaks."""
    (sf, Lf), (sr, Lr) = mirror(10, 1.56, 33.163), mirror(15, 3.12, 29.728)
    d = laser(1032.8, L=400 * UM, Lp=80 * UM, sf=sf, Lf=Lf, sr=sr, Lr=Lr, kappa=490.0, alpha=2.0, ng=3.65, ngp=3.65, R1=0.0)
    peak = lambda end, x: float(np.max(np.abs(d.side(2 * np.pi / (np.linspace(x - 1.5, x + 1.5, 3001) * 1e-7), end)[0]) ** 2))
    for end, x, R in ((1, 1032.8, 0.38), (1, 1019.7, 0.38), (1, 1006.8, 0.345), (1, 994.3, 0.275), (2, 1032.8, 0.91), (2, 1018.2, 0.875), (2, 1008.5, 0.75), (2, 1003.8, 0.61)):
        assert peak(end, x) == pytest.approx(R, abs=0.05), (end, x)
    seen = {round(wl(d.modes(d.align((v, 0, 0), sign=1), 1)[0][0]), 1) for v in np.linspace(0, 0.0072, 37)}
    for x in (1032.6, 1037.6, 1042.6, 1047.6, 1052.6):                     # and no others
        assert min(abs(x - v) for v in seen) < 0.3
    assert all(min(abs(x - v) for x in (1032.6, 1037.6, 1042.6, 1047.6, 1052.6)) < 0.5 for v in seen)


def test_gain_spectrum_picks_the_mode():
    """With gain that falls off, a mode needs (loss inside + outside) / S. Without it, nothing changes."""
    (sf, Lf), (sr, Lr) = mirror(5, 4, 68.5), mirror(12, 6, 61.5)
    p = dict(L=550 * UM, Lp=75 * UM, sf=sf, Lf=Lf, sr=sr, Lr=Lr, kappa=250.0, alpha=6.0, R1=0.0, ai=10.0)
    d = laser(**p, S=lambda lam: 1 - 0.5 * ((lam - 1558) / 10) ** 2)
    m = d.modes()
    assert wl(m[0][0]) == pytest.approx(1555, abs=0.3) and wl(laser(**p).modes()[0][0]) == pytest.approx(1550, abs=0.01)
    need = [(10 + v[1] / d.L) / d.S(wl(v[0])) for v in m]
    assert need == sorted(need) and d.lead(m[0], m[1]) / d.L == pytest.approx(d.S(wl(m[1][0])) * (need[1] - need[0]), rel=1e-9)
    s = template("inp_1550nm_sgdbr_ucsb")
    s["active_region"]["spectrum"] = {"mode": "shape", "peak_nm": 1535, "fwhm_nm": 40, "shape": "parabolic"}
    r = json.loads(api.run_dbr(json.dumps(s)))["dbr"]["results"]
    assert r["wavelength"] < 1549 and r["active_model"]["threshold"]["g_peak"] > r["g_th"]


def test_sgdbr_template():
    """UCSB SGDBR laser: the phase section holds a mode on the peak of the mirrors, and the two mirrors reach more than the measured 1532 to 1560 nm."""
    d = template("inp_1550nm_sgdbr_ucsb")
    o = json.loads(api.run_dbr(json.dumps(d), "null", 13))["dbr"]
    r, w = o["results"], np.array(o["map"]["wavelength"])
    assert o["map"]["axes"] == "mirrors" and w.min() < 1532 and w.max() > 1560 and np.array(o["map"]["smsr_dB"]).min() > 25
    assert r["repeat_nm"] == pytest.approx(45, abs=1) and r["wavelength"] == pytest.approx(r["comb_nm"], abs=0.1)
    assert design.to_file(d)["version"] == 8
    # measured thresholds of similar lasers: 35, 38 and 39 mA; the gain curve is fitted to 3 um wide amplifiers, the curve of 50 um wide lasers gives 10 mA
    assert r["active_model"]["threshold"]["I_th_mA"] == pytest.approx(37, abs=2)
    d["active_region"]["curve"] = {"key": "ingaasp_70A", "current": "J"}
    assert json.loads(api.run_dbr(json.dumps(d)))["dbr"]["results"]["active_model"]["threshold"]["I_th_mA"] == pytest.approx(10.5, abs=0.5)


def test_phase_section_is_set():
    (sf, Lf), (sr, Lr) = mirror(5, 4, 68.5), mirror(12, 6, 61.5)
    d = laser(L=550 * UM, Lp=75 * UM, sf=sf, Lf=Lf, sr=sr, Lr=Lr, kappa=250.0, alpha=6.0, R1=0.0, comb=2.0, tune=500.0)
    for sign in (-1, 1):
        dn = d.align((0.0, 0.0, 0.0), sign=sign)
        assert 0 < sign * dn[1] < 1550 / 150e3 and wl(d.modes(dn, 1)[0][0]) == pytest.approx(1550, abs=0.05)


def test_tuning():
    """Coldren Eqs. 3.75 and 3.76, with the group index of the grating: the peak moves by lam dn / ng, a mode by its share of the round trip."""
    d = laser(Lp=100 * UM, kappa=60.0)
    m0, dn = d.modes()[0], 1e-4
    delay = 3.8 * (300 + 100) + 3.8 * math.tanh(0.6) / 120 / UM
    assert wl(d.modes((0, dn, 0))[0][0]) - wl(m0[0]) == pytest.approx(1550 * dn * 100 / delay, rel=0.01)
    assert wl(d.modes((0, 0, dn))[0][0]) - wl(m0[0]) == pytest.approx(1550 * dn * (delay - 1520) / 3.8 / delay, rel=0.01)
    far = wl(d.modes((0, 0, 0.01))[0][0]) - 1550
    assert far == pytest.approx(1550 * 0.01 / 3.8, abs=0.4)


def test_published_tunable_laser():
    """Oh et al., Opt. Express 27, 29241 (2019): 0.24 W/A from the cleaved facet, side modes more than 40 dB down. Injection efficiency, losses and one
    spacer are assumed (see the template's notes), so this only shows that the numbers are consistent."""
    d = template("inp_1310nm_dbr_etri2019")
    o = json.loads(api.run_dbr(json.dumps(d)))["dbr"]
    r = o["results"]
    assert r["kappa_cm"] == pytest.approx(30, rel=0.02) and r["slope_1_W_per_A"] == pytest.approx(0.24, rel=0.1) and r["smsr_dB"] > 40
    assert o["tuning"]["wavelength"][-1] - o["tuning"]["wavelength"][0] == pytest.approx(15, abs=1)


@pytest.mark.parametrize("passive", ["same", "etched", "butt"])
def test_passive_sections(passive):
    d = template()
    d["cavity"]["dbr"] = dict(enabled=True, passive=passive, front="grating", front_um=80, rear_um=150, phase_um=60, kappa_cm=90, R1=0, R2=0)
    s = Structure.from_dict(d)
    names = [f.src.name for f in dbr.passive_stack(s, passive, dbr.GUIDE).flatten()]
    assert {"same": "Wells" not in names and len(names) > 10, "etched": names == ["Stop etch (InP)", "Waveguide (1.41 µm)"], "butt": "Regrown guide" in names}[passive], names
    lay = json.loads(api.dbr_layers(json.dumps(d)))
    assert lay["ok"] and lay["suggested"] and design.to_file(d)["version"] == 7 and design.from_file(design.to_file(d))["cavity"]["dbr"] == d["cavity"]["dbr"]
    o = json.loads(api.run_dbr(json.dumps(d), "null", 3))
    r = o["dbr"]["results"]
    assert r["wavelength"] == pytest.approx(d["design_wavelength"], abs=1e-3) and len(o["dbr"]["map"]["wavelength"]) == 3
    assert (r["joint"] == 1) is (passive == "same") and 0.5 < r["joint"] <= 1
    d["cavity"]["dbr"].update(front="facet", rear="facet")
    assert "needs a grating" in json.loads(api.run_dbr(json.dumps(d)))["error"]
