"""Heat flow (heat.py) against an exact solution, published calculations and measured thermal resistances."""
import json
from pathlib import Path

import numpy as np
import pytest

from eel_sim import api, design, heat
from eel_sim.structure import Structure

EX = Path(__file__).resolve().parents[1] / "examples"


def layer(name, material, t, x=0.0, y=0.0, active=False):
    d = dict(name=name, material=material, thickness=t, thickness_unit="nm", x=x, y=y)
    return {**d, "layer_type": "active"} if active else d


def laser(stack, substrate, lam, length, ridge, **settings):
    return Structure.from_dict(dict(name="t", design_wavelength=lam, temperature=27, top=layer("air", "Air", 0), substrate=layer(substrate, substrate, 0), stack=stack,
                                    cavity=dict(length_um=length), ridge=dict(enabled=True, **ridge, heat=dict(enabled=True, **settings))))


def solve(s, refine=1.0):
    c = heat.CrossSection(s, refine).solve()
    assert c.flux == pytest.approx(1, abs=1e-6)                      # all heat reaches the heat sink
    return c.mean / (s.cavity["length_um"] * 1e-6)


def bare(w=10.0, chip=300.0, sub=100.0, angles=(90, 90)):
    """A thin heated strip on a uniform block."""
    return laser([layer("cap", "InP", 5), layer("well", "InP", 5, active=True)], "InP", 1300, 1000, dict(width_um=w, etch_nm=4, angle_left_deg=angles[0], angle_right_deg=angles[1], insulator=dict(material="SiO2", thickness_nm=0), metals=[]),
                 chip_um=chip, substrate_um=sub, solder=dict(material="In", thickness_um=0))


@pytest.mark.parametrize("w, chip, sub", [(10, 300, 100), (3, 300, 100), (100, 400, 85)])
def test_strip_on_a_block(w, chip, sub):
    """Exact Fourier series for a strip of uniform heat on a block with insulated sides, cooled from below."""
    k = 2 * np.pi * np.arange(1, 40000) / chip
    exact = (sub / chip + np.sum(2 / chip * np.sinc(k * w / 2 / np.pi) ** 2 * np.tanh(k * sub) / k)) / 68 / 1e-3
    assert solve(bare(w, chip, sub)) == pytest.approx(exact, rel=0.01)


def test_unequal_walls_use_the_whole_cross_section():
    assert solve(bare(angles=(90, 89.9))) == pytest.approx(solve(bare()), rel=1e-3)


def test_inp_ridge_p_side_down():
    """Nakwaski and Both, Opt. Appl. 20, 143 (1990), Table 4: 52 or 59 K/W calculated, 55 to 61 measured."""
    d = design.from_file(json.loads((EX / "inp_1300nm_ridge_pdown_1990.eel.json").read_text("utf-8")))
    full = solve(Structure.from_dict(d))
    assert full == pytest.approx(52, abs=2) and solve(Structure.from_dict(d), 2) == pytest.approx(full, rel=0.005)
    d["ridge"]["heat"]["fill_sides"] = False
    assert 83 < solve(Structure.from_dict(d)) < 114                    # their two models of a channel without solder


def gaas(mount, w=10, gold=900, submount=240):
    """Martin, Bona and Wolf, IEEE J. Quantum Electron. 28, 2582 (1992): 670 nm ridge laser, 300 um long. Their etch depth is not given."""
    return solve(laser([layer("cap", "AlGaAs", 200), layer("p", "AlGaInP", 1000, 0.35), layer("w", "AlGaInP", 60, active=True), layer("n", "AlGaInP", 1000, 0.35)], "AlGaAs", 670, 300,
                       dict(width_um=w, etch_nm=1000, insulator=dict(material="Si3N4", thickness_nm=200), metals=[dict(material="Au", thickness_nm=gold)] if gold else []), mount=mount, substrate_um=150, chip_um=300,
                       solder=dict(material="AuSn", thickness_um=2.5), submount=dict(material="CuW", thickness_um=400), conductivity=dict(CuW=submount, Si3N4=12)))


@pytest.mark.parametrize("mount, slope", [("n", 44), ("p", 59)])
def test_effect_of_the_submount(mount, slope):
    """Slope of R against 1/k of the submount, in 1/cm (their Fig. 2)."""
    assert (gaas(mount) - gaas(mount, submount=2000)) / (1 / 2.4 - 1 / 20) == pytest.approx(slope, rel=0.06)


def test_gold_on_top_of_a_p_side_up_laser():
    """0.2 and 0.9 um of gold lower R by 17 and 29%; with 5 um it is still about 60% above p-side down."""
    r = [gaas("n", 5, g) for g in (0, 200, 900, 5000)]
    assert 1 - r[1] / r[0] == pytest.approx(0.17, abs=0.02) and 1 - r[2] / r[0] == pytest.approx(0.29, abs=0.02)
    assert r[3] / gaas("p", 5) == pytest.approx(1.6, abs=0.1)


@pytest.mark.parametrize("length, paper", [(600, 34.3), (900, 22.3), (1200, 16.9)])
def test_gan_ridge(length, paper):
    """Dabrowka et al., Opto-Electron. Rev. 30, e144115 (2022), Table 3: calculated, 2 um ridge, p-side up on copper, their conductivities."""
    rows = [("p-GaN", 210, 78.8), ("p-AlGaN", 650, 50), ("superlattice", 36, 28), ("p-InGaN", 65, 15.1), ("wells", 16, 12), ("n-InGaN", 50, 15.1), ("n1", 350, 74.8), ("n2", 800, 33.7), ("n3", 2000, 75)]
    s = laser([layer(n, "Generic", t, active=n == "wells") for n, t, _ in rows], "GaN", 430, length, dict(width_um=2, etch_nm=860, insulator=dict(material="SiO2", thickness_nm=200), metals=[dict(material="Au", thickness_nm=1000)]),
              substrate_um=300, chip_um=4500, solder=dict(material="PbSn", thickness_um=5), submount=dict(material="Cu", thickness_um=5000, width_um=20000),
              conductivity={"GaN": 150, "SiO2": 1.38, "PbSn": 50, **{f"Generic: {n}": k for n, _, k in rows}})
    assert solve(s) == pytest.approx(paper, rel=0.03)


def test_conductivities():
    k = lambda *a: heat.conductivity(*a)[0]
    assert k("InGaAs", 0.53) == pytest.approx(4.57, rel=0.06) and k("InAlGaAs", 1.0) == pytest.approx(2.24, rel=0.03)       # Jaffe et al. 2019, measured
    assert k("AlGaAs", 0) == pytest.approx(44, rel=0.01) and k("InGaAsP", 0) == pytest.approx(68, rel=0.01)
    assert k("InGaAsP_xy", 0.28, 0.62) == pytest.approx(5.5, rel=0.25) and k("InGaAsP_xy", 0.09, 0.2) == pytest.approx(9.6, rel=0.15)     # Nakwaski and Both


def test_output_power_with_heating():
    a = dict(I_th=20, slope=0.4, volt=0.9)
    cold = heat.continuous(R=0.0, currents=[10, 40], **a)
    assert cold["P"] == pytest.approx([0, 8]) and cold["dT"] == pytest.approx([0, 0])
    q = heat.continuous(R=80.0, ohm=4, T0=60, T1=120, currents=[60], **a)
    dT, P = q["dT"][0], q["P"][0]
    assert dT == pytest.approx(80 * (0.06 * (0.9 + 0.24) - P / 1000), rel=1e-3)
    assert P == pytest.approx(0.4 * (60 - 20 * np.exp(dT / 60)) * np.exp(-dT / 120), rel=1e-3)
    c = heat.continuous(R=80.0, ohm=4, T0=60, T1=120, **a)
    assert 0 < np.argmax(c["P"]) < len(c["I"]) - 1                     # rolls over


def test_interface_and_file():
    d = design.from_file(json.loads((EX / "gan_440nm_4qw_ridge_fbh2015.eel.json").read_text("utf-8")))
    r = {}
    for m in "np":
        d["ridge"]["heat"].update(enabled=True, mount=m, series_ohm=10, T0_K=150, T1_K=300)
        o = json.loads(api.run_heat(json.dumps(d), json.dumps({"I_th_mA": 100, "slope_W_per_A": 0.8})))
        assert o["ok"], o
        r[m] = o["heat"]
    assert r["p"]["R_th"] < r["n"]["R_th"] and r["p"]["op"]["dT"] < r["n"]["op"]["dT"]
    f = design.to_file(d)
    assert f["version"] == 5 and design.from_file(f)["ridge"]["heat"]["mount"] == "p"
