"""The saved file format, the loss split, and the entry points the browser calls."""
import json
import math
import pathlib

import numpy as np
import pytest

from eel_sim import api, design, fabry_perot as fp, gain, slab
from eel_sim.structure import Structure

EX = pathlib.Path(__file__).resolve().parents[1] / "examples"
INP = json.loads((EX / "inp_1550nm_6qw_ucsb1999.eel.json").read_text("utf-8"))


def solve(d):
    return fp.analyze(Structure.from_dict(d))


@pytest.mark.parametrize("path", sorted(EX.glob("*.eel.json")), ids=lambda p: p.stem)
def test_examples_round_trip_through_the_file(path):
    f = json.loads(path.read_text("utf-8"))
    r = f["cross_sections"][0].get("ridge") or {}
    assert f["version"] == (10 if (f["laser"].get("pic") or {}).get("enabled") else 9 if (f["laser"].get("eam") or {}).get("enabled") else 8 if (f["laser"].get("dbr") or {}).get("rear") == "sampled" else 7 if "dbr" in f["laser"] else 5 if (r.get("heat") or {}).get("enabled") else 3 if r else 2) and f["notes"]
    assert design.to_file(design.from_file(f)) == f


def test_starter_file_still_opens():
    d = design.from_file(INP)
    assert design.from_file({"format": "eel-sim", "version": 1, **d}) == d


def test_designs_this_version_cannot_solve_are_refused():
    for change in (lambda f: f["sections"].append({"name": "Mirror", "role": "grating", "length_um": 100, "cross_section": 0}),
                   lambda f: f["cross_sections"][0]["regions"].append(f["cross_sections"][0]["regions"][0]),
                   lambda f: f.update(version=11), lambda f: f.update(format="vcsel-sim")):
        f = json.loads(json.dumps(INP))
        change(f)
        with pytest.raises(ValueError):
            design.from_file(f)


def test_loss_split_matches_the_te_closed_form():
    """Im(n_eff^2) = sum of Im(n_j^2) times the share of |E|^2 in layer j, so alpha_j = 2 k0 Im(n_j^2) share_j / (2 n_eff)."""
    d = design.from_file(INP)
    d["substrate"]["absorption"], d["stack"][1]["absorption"], d["top"]["absorption"] = 3.0, 12.0, 25.0
    r = solve(d)
    k0 = 2 * np.pi / 1536e-7
    s = Structure.from_dict(d)
    for row, L in ((r["layers"][0], s.top), (r["layers"][2], s.stack[1]), (r["layers"][-1], s.substrate)):
        expect = k0 * (complex(L.index(1536.0)) ** 2).imag * row["overlap"] / r["n_eff"].real
        assert row["alpha_cm"] == pytest.approx(expect, rel=1e-4)
    assert r["alpha_absorption"] == pytest.approx(r["mode"].loss_cm(1536), rel=1e-4)
    assert r["alpha_i"] == pytest.approx(r["alpha_absorption"] + 10.0, rel=1e-4)


def test_following_a_mode_gives_the_same_answer_as_a_fresh_search():
    n, d = [3.17, 3.31, 3.51 + 1e-4j, 3.31, 3.17], [300, 40, 300]
    for m in slab.modes(n, d, 1300, max_modes=3):
        assert abs(slab.modes(n, d, 1300, guess=m.n_eff + 1e-5)[0].n_eff - m.n_eff) < 1e-12


def test_inp_template_against_the_papers():
    """Piprek, Abraham, Bowers, IEEE J. Quantum Electron. 36, 366 (2000), 269 um laser at 20 C. Measured: eta_d 0.57, 114 mA,
    743 A/cm^2. Calculated there: mirror loss 47 cm^-1, confinement factor 0.074 (0.072 in the 1999 paper). The threshold uses
    another laser's gain curve (Coldren Table 4.5), so it is held to 10% only."""
    r = solve(design.from_file(INP))
    th = r["active_model"]["threshold"]
    assert r["n_wells"] == 6 and r["alpha_i"] == 10.0
    assert r["alpha_m"] == pytest.approx(47, abs=0.5)
    assert r["eta_d"] == pytest.approx(0.57, abs=0.015)
    assert r["overlap_active"] == pytest.approx(0.073, abs=0.002) and r["gamma"] == pytest.approx(0.074, rel=0.06)
    assert th["I_th_mA"] == pytest.approx(114, rel=0.1) and th["J_th_terminal"] == pytest.approx(743, rel=0.1)


@pytest.mark.parametrize("name, overlap, eta_d_inv", [("inp_1550nm_10qw_centered_ucsb2004", 0.123, 3.0), ("inp_1550nm_5qw_offset_ucsb2004", 0.016, 4.85)])
def test_centered_and_offset_wells_against_raring(name, overlap, eta_d_inv):
    """Raring et al., J. Crystal Growth 273, 26 (2004): the authors' own confinement factors, with the indices read from their
    Fig. 2, and the measured inverse differential efficiency near 750 and 1400 um (Fig. 11). The offset stack in their Table 1 has a
    15 nm thicker spacer than their text, which lowers its confinement."""
    r = solve(design.from_file(json.loads((EX / f"{name}.eel.json").read_text("utf-8"))))
    assert r["overlap_active"] == pytest.approx(overlap, rel=0.01 if overlap > 0.1 else 0.15)
    assert 1 / r["eta_d"] == pytest.approx(eta_d_inv, rel=0.06)


def test_threshold_of_the_piprek_laser_with_the_raring_gain_curve():
    """A gain curve measured on one set of lasers predicts the measured threshold (114 mA) of another."""
    f = json.loads(json.dumps(INP))
    f["active_region"]["curve"]["key"] = "ingaasp_70A"
    assert solve(design.from_file(f))["active_model"]["threshold"]["I_th_mA"] == pytest.approx(114, rel=0.05)


def test_measured_thresholds_of_the_sysak_lasers():
    """Threshold current density against threshold modal gain of 50 um lasers with seven offset wells, read from Sysak et al. (2007), Fig. 4,
    and their confinement factor 0.062 (IEEE Photon. Technol. Lett. 18, 1630 (2006)). The gain curve comes from other lasers and the
    indices from the material models, so this is a prediction."""
    d = design.from_file(json.loads((EX / "inp_1550nm_7qw_offset_ucsb2006.eel.json").read_text("utf-8")))
    assert solve(d)["gamma"] == pytest.approx(0.062, rel=0.08)
    for modal_gain, j_measured in ((18, 365), (23.7, 410), (27.6, 450), (35.3, 540), (58, 850)):
        d["cavity"]["length_um"] = 1e4 * np.log(1 / 0.3) / (modal_gain - 10.036)
        r = solve(d)
        assert r["modal_gain_th"] == pytest.approx(modal_gain, rel=0.01)
        assert r["active_model"]["threshold"]["J_th"] == pytest.approx(j_measured, rel=0.17)


def _example(name):
    return design.from_file(json.loads((EX / f"{name}.eel.json").read_text("utf-8")))


@pytest.mark.parametrize("d_co, d_cl, eta_i, alpha_i, modal_gain, i_th, eta_d", [
    (750, 700, 0.97, 1.0, 17.7, 279, 0.90), (1000, 500, 0.95, 1.1, 16.0, 291, 0.86), (1200, 400, 0.92, 0.8, 14.8, 314, 0.86),
    (1500, 350, 0.88, 0.7, 13.2, 354, 0.84), (2000, 300, 0.87, 0.7, 11.8, 402, 0.80)])
def test_808_nm_lasers_with_five_waveguides(d_co, d_cl, eta_i, alpha_i, modal_gain, i_th, eta_d):
    """Knauer et al., Semicond. Sci. Technol. 20, 621 (2005), Table 1: measured modal gain coefficient, threshold and efficiency of
    1 mm lasers. The gain curve comes from the fourth structure only; TM mode."""
    d = _example("gaas_808nm_1qw_fbh2005")
    st = d["stack"]
    st[1]["thickness"] = st[5]["thickness"] = d_cl
    st[2]["thickness"] = st[4]["thickness"] = d_co
    d["cavity"].update(eta_i=eta_i, alpha_extra_cm=0.0)
    d["cavity"]["alpha_extra_cm"] = alpha_i - solve(d)["alpha_i"]
    r = solve(d)
    assert r["polarization"] == "TM" and not r["active_model"]["threshold"]["warnings"]
    assert 1240 * r["gamma"] == pytest.approx(modal_gain, rel=0.12)
    assert r["active_model"]["threshold"]["I_th_mA"] == pytest.approx(i_th, rel=0.12)
    assert r["eta_d"] == pytest.approx(eta_d, rel=0.03)


def test_1150_nm_lasers_with_thick_gaas_waveguides():
    """Erbert et al., IEEE J. Sel. Topics Quantum Electron. 11, 1217 (2005): calculated confinement 0.74% (two wells) and 0.35% (one),
    measured modal gain coefficients 11 cm^-1 (two wells) and 22, 9, 6 cm^-1 (one well, 0.2, 2.0 and 3.4 um waveguides)."""
    d = _example("gaas_1150nm_2qw_fbh2005")
    r = solve(d)
    assert r["gamma"] == pytest.approx(0.0074, rel=0.05) and not r["leaky"]
    assert r["active_model"]["threshold"]["J_th_terminal"] == pytest.approx(310, rel=0.1)
    del d["stack"][4:6]
    for width, clad, modal_gain in ((200, 900, 22), (2000, 900, 9), (3400, 450, 6)):
        d["stack"][1]["thickness"] = d["stack"][5]["thickness"] = clad
        d["stack"][2]["thickness"] = d["stack"][4]["thickness"] = width / 2
        r = solve(d)
        assert 1550 * r["gamma"] == pytest.approx(modal_gain, rel=0.12)
    assert r["gamma"] == pytest.approx(0.0035, rel=0.03)


@pytest.mark.parametrize("name, overlap, alpha_i, alpha_metal", [("a", 0.0095, 26.5, 7.3), ("b", 0.0101, 20.5, 1.4)])
def test_450_nm_waveguides_against_muziol(name, overlap, alpha_i, alpha_metal):
    """Muziol et al., Acta Phys. Pol. A 122, 1031 (2012), Table: the authors' own confinement, internal loss and metal loss. InGaN
    indices by the paper's procedure from this tool's GaN index."""
    r = solve(_example(f"gan_450nm_1qw_{name}_unipress2012"))
    assert r["overlap_active"] == pytest.approx(overlap, rel=0.08)
    assert r["alpha_i"] == pytest.approx(alpha_i, rel=0.08)
    assert r["layers"][0]["alpha_cm"] == pytest.approx(alpha_metal, abs=1.2)


def test_1310_nm_superlattice_laser():
    """Babichev et al., arXiv:2408.02469, structure 2: 1 mm laser, about 1.4 kA/cm^2 and an external efficiency of 0.37."""
    r = solve(_example("inp_1310nm_superlattice_2024"))
    assert r["n_wells"] == 23
    assert r["active_model"]["threshold"]["J_th_terminal"] == pytest.approx(1400, rel=0.1)
    assert r["eta_d"] == pytest.approx(0.37, rel=0.08)


def test_m_plane_gan_laser_against_its_length_study():
    """Farrell et al., Appl. Phys. Lett. 99, 171115 (2011): threshold current density at the contact and inverse differential efficiency
    read from Fig. 2(a). The gain curve is theirs; with their confinement (0.087) it must return their thresholds, and with the
    confinement calculated here it stays within 20%."""
    d = _example("gan_412nm_3qw_mplane_ucsb2011")
    assert solve(d)["overlap_active"] == pytest.approx(0.087, rel=0.16)
    curve = gain.curve({"key": "ingan_80A_farrell"})
    for length, j_kA, eta_d_inv in ((150, 10.5, None), (300, 5.9, None), (600, 3.75, 2.1), (900, 2.95, 2.3), (1200, 2.65, 2.5),
                                    (1500, 2.4, 2.75), (1800, 2.25, 3.15)):
        d["cavity"]["length_um"] = length
        r = solve(d)
        assert r["active_model"]["threshold"]["J_th_terminal"] / 1e3 == pytest.approx(j_kA, rel=0.2)
        assert eta_d_inv is None or 1 / r["eta_d"] == pytest.approx(eta_d_inv, rel=0.04)
        t = gain.threshold(r["modal_gain_th"] / 0.087, 3, 8.0, curve, eta_i=0.66)
        assert t["J_th_terminal"] / 1e3 == pytest.approx(j_kA, rel=0.05)


def test_ryu_c_plane_curve_returns_its_own_lasers():
    """Ryu et al., Appl. Phys. Lett. 93, 011105 (2008): the fit, with the paper's confinement, loss and efficiency, gives back the
    threshold current densities (at the contact) and slopes measured on the same lasers, read from its figures. Not a prediction."""
    curve = gain.curve({"key": "ingan_25A_ryu"})
    for length, j_kA, eta_d_inv in ((650, 1.86, 3.6), (850, 1.64, 4.1), (1050, 1.52, 5.0), (1250, 1.41, 5.8), (1450, 1.38, 6.35)):
        alpha_m = math.log(1 / (0.56 * 0.95)) / (2 * length * 1e-4)
        t = gain.threshold((10.5 + alpha_m) / 0.007, 1, 2.5, curve, eta_i=0.89)
        assert t["J_th_terminal"] / 1e3 == pytest.approx(j_kA, rel=0.05)
        assert (10.5 + alpha_m) / alpha_m / 0.89 == pytest.approx(eta_d_inv, rel=0.06)


def test_thick_cladding_keeps_the_mode_and_its_overlap():
    """Behind a cladding many decay lengths thick, more cladding changes nothing: neither the search nor the field may lose the mode."""
    n = [1.0, 2.515, 2.56, 2.776, 2.56, 2.515, 2.515]
    thin, thick = (slab.modes(n, [1000, 50, 24, 50, t], 412)[0] for t in (1500, 12000))
    assert thick.n_eff == pytest.approx(thin.n_eff, abs=1e-9)
    assert thick.overlap[3] == pytest.approx(thin.overlap[3], rel=1e-6)
    assert slab.modes(n, [1000, 50, 24, 50, 12000], 412, guess=thin.n_eff + 5e-3)[0].n_eff == pytest.approx(thin.n_eff, abs=1e-9)


def test_browser_calls():
    d = json.dumps(json.loads(api.load_file(json.dumps(INP)))["design"])
    for out in (api.material_catalog(), api.gain_catalog(), api.node_info(d), api.layer_table(d), api.index_profile(d),
                api.csv_export(d, "structure"), api.run_analysis(d), api.save_file(d)):
        assert json.loads(out)["ok"], out
    assert json.loads(json.loads(api.save_file(d))["text"]) == INP
    bad = json.loads(d)
    bad["cavity"]["mode"] = 4
    r = json.loads(api.run_analysis(json.dumps(bad)))
    assert not r["ok"] and "TE4" in r["error"]
