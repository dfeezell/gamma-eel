"""Fabry-Perot threshold and gain curves against Coldren's worked in-plane lasers, and a published GaN laser."""
import json
import pathlib

import pytest

from eel_sim import design, fabry_perot as fp, gain, materials
from eel_sim.structure import Structure

EX = pathlib.Path(__file__).resolve().parents[1] / "examples"


def test_coldren_table_5_1_in_plane_laser():
    """Table 5.1, in-plane column: 80 A In0.2Ga0.8As/GaAs well, 2 x 250 um, Gamma 0.032, R 0.32, alpha_i 5 cm^-1."""
    cv = gain.curve({"key": "ingaas_gaas_80A"})
    # the table's tau_p = 2.77 ps with 50.6 cm^-1 fixes its group index
    r = fp.cavity(5.0, 0.032, 250, 0.32, 0.32, n_g=4.2, eta_i=0.8, wavelength_nm=980)
    assert r["alpha_m"] == pytest.approx(45.6, rel=1e-3)
    assert r["g_th"] == pytest.approx(1580, rel=2e-3)
    assert r["tau_p_ps"] == pytest.approx(2.77, rel=3e-3)
    assert r["F1"] == pytest.approx(0.5)
    assert r["eta_d"] * r["F1"] == pytest.approx(0.36, rel=5e-3)
    th = gain.threshold(r["g_th"], 1, 8.0, cv, eta_i=0.8, width_um=2, length_um=250)
    assert th["N_th"] == pytest.approx(3.77e18, rel=2e-3)
    assert th["J_th"] == pytest.approx(178.3, rel=3e-3)
    assert th["I_th_mA"] == pytest.approx(1.11, rel=5e-3)
    assert th["a"] == pytest.approx(5.34e-16, rel=2e-3)
    m = gain.modulation(th, 0.032, r["tau_p_ps"], r["g_th"], 3.31)
    assert m["f_R_GHz"] == pytest.approx(2.904, rel=5e-3)
    assert m["N_p"] == pytest.approx(2.43e14, rel=5e-3)
    assert m["K_ns"] == pytest.approx(0.265, rel=5e-3)


def test_coldren_example_4_7_ridge_laser():
    """Example 4.7: 5 x 8 nm GaAs wells, 800 x 3 um, Gamma 0.055, alpha_i 14, R 0.32: 28.24 cm^-1, 3.22e18, 24 mA."""
    r = fp.cavity(14.0, 0.055, 800, 0.32, 0.32, n_g=4.0, eta_i=0.75)
    assert r["modal_gain_th"] == pytest.approx(28.24, rel=1e-3)
    cv = {"label": "ex 4.7", "N": (2.6, 0.0, 2400), "J": None, "well_nm": 8.0, "ref": "", "tm": False}
    th = gain.threshold(r["g_th"], 5, 8.0, cv, eta_i=0.75, width_um=3, length_um=800, route="N", abc=(0, 1e-10, 4e-30))
    assert th["N_th"] == pytest.approx(3.22e18, rel=1e-3)
    assert th["I_th_mA"] == pytest.approx(24.0, rel=3e-3)


def test_unequal_facets_share_the_output():
    r = fp.cavity(5, 0.03, 1000, 0.05, 0.95, n_g=4)
    p1, p2 = 0.95, (0.05 / 0.95) ** 0.5 * 0.05
    assert r["F1"] == pytest.approx(p1 / (p1 + p2)) and r["F1"] > 0.98


def test_published_gan_laser_file_solves():
    s = Structure.from_dict(design.from_file(json.loads((EX / "gan_405nm_kawaguchi2016.eel.json").read_text())))
    r = fp.analyze(s)
    assert Structure.from_dict(s.to_dict()).to_dict() == s.to_dict()
    assert r["n_wells"] == 2 and 2.520 < r["n_eff"].real < 2.528
    assert r["gamma"] == pytest.approx(r["overlap_active"] * 2.622 / r["n_eff"].real, rel=0.02)
    assert r["alpha_m"] == pytest.approx(12.2, abs=0.1)


def test_gain_polarization_is_checked():
    tm = gain.curve({"key": "ingaas_inp_120A_t037"})
    te = gain.curve({"key": "ingaas_inp_60A_0"})
    warn = lambda c, w, p: any("gain but the mode" in x for x in gain.threshold(800, 1, w, c, polarization=p)["warnings"])
    assert not warn(tm, 12, "TM") and warn(tm, 12, "TE")
    assert not warn(te, 6, "TE") and warn(te, 6, "TM")


def test_material_values_carried_over():
    """Spot values of the GAMMA-VCSEL database at commit 4796410."""
    for key, lam, x, n in (("AlGaAs_Gehrsitz", 980, 0.0, 3.5200), ("AlGaAs_Gehrsitz", 980, 0.3, 3.3159), ("GaN", 450, 0, 2.4869),
                           ("AlGaN", 450, 0.0, 2.4509), ("InP", 1550, 0, 3.1649), ("AlGaInP_Adachi", 650, 0.51, 3.0577)):
        assert materials.index(key, lam, x).real == pytest.approx(n, abs=1.1e-4)
