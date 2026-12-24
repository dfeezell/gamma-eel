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


def test_against_every_period():
    """Transfer matrices through each index step of a laser with a front grating, a phase section and a lossy rear grating."""
    n, dn, lam0, a_p = 3.2, 0.02, 1550.0, 12e-7
    half = lam0 / (2 * n)
    Nf, Ng, Np, Nr = 120, 500, 160, 300
    cells = []                                                             # (nm, index step, gain section?); a grating's crest faces the gain section
    crest = [(half / 4, dn / 2, False), (half / 2, -dn / 2, False), (half / 4, dn / 2, False)]
    cells += crest * Nf + [(Ng * half, 0.0, True), (Np * half, 0.0, False)] + crest * Nr

    def miss(lam, a):
        k0 = 2 * np.pi / lam
        E, H = 1.0 + 0j, -1.0 + 0j                                        # air at facet 1
        for d, step, active in cells:
            m = n + step - 1j * (a if active else -a_p) / (2 * k0)
            c, s = np.cos(m * k0 * d), 1j * np.sin(m * k0 * d)
            E, H = c * E + s / m * H, s * m * E + c * H
        return (H - n * E) / abs(H + n * E)                              # rear end in glass of index n
    r = (n - 1) / (n + 1)
    las = laser(L=Ng * half * 1e-7, Lf=Nf * half * 1e-7, Lp=Np * half * 1e-7, Lr=Nr * half * 1e-7, kappa=2 * dn / (lam0 * 1e-7), ng=n, ngp=n, alpha=a_p * 1e7, R1=r * r)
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
