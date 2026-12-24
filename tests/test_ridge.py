"""The two-dimensional ridge solver against published waveguides, the one-dimensional solver and its own identities."""
import json
import pathlib

import numpy as np
import pytest

from eel_sim import design, fabry_perot as fp, ridge
from eel_sim.structure import Structure

EX = pathlib.Path(__file__).resolve().parents[1] / "examples"
BARE = {"insulator": None, "metals": []}


def layer(name, n, d, active=False, alpha=0.0):
    return {"kind": "layer", "name": name, "material": "Generic", "index_mode": "fixed", "n_real": n, "thickness": d, "absorption": alpha,
            "layer_type": "active" if active else "undoped"}


def guide(layers, substrate, lam, pol="TE", **settings):
    d = {"name": "test", "design_wavelength": lam, "top": layer("Air", 1.0, 0), "substrate": layer("Substrate", substrate, 0), "stack": layers,
         "cavity": {"polarization": pol, "length_um": 1000, "R1": 0.3, "R2": 0.3, "eta_i": 0.8}, "ridge": {**BARE, **settings}}
    return d


def solve(d, **k):
    return ridge.analyze(Structure.from_dict(d), grid=(21, 21), **k)[0]


@pytest.mark.parametrize("etch, te, tm", [(300, 3.4141, 3.4125), (500, 3.4131, 3.4116), (800, 3.4123, 3.4109)])
def test_rib_waveguide_benchmark(etch, te, tm):
    """3 um wide rib, 1 um of n = 3.44 on 3.40, 1.15 um: O. V. Ivanova et al., arXiv:1307.1315, Figs. 10 and 11 (film mode
    matching), read from the plots to about 1e-4."""
    for pol, n in (("TE", te), ("TM", tm)):
        r = solve(guide([layer("Core", 3.44, 1000, True)], 3.40, 1150, pol, width_um=3, etch_nm=etch))
        assert r["n_eff"] == pytest.approx(n, abs=1.5e-4)


def test_ridge_with_one_slanted_wall():
    """InGaAsP/InP polarization converter with one vertical and one 52 degree wall, same paper, Fig. 13: n_eff 3.2225 (film mode
    matching, 320 modes) and 3.2223 (the authors' method)."""
    d = guide([layer("InP", 3.17, 500), layer("InGaAsP", 3.27, 1300, True)], 3.17, 1550, width_um=1.15, etch_nm=1700,
              angle_left_deg=90, angle_right_deg=52)
    for pol in ("TE", "TM"):
        d["cavity"]["polarization"] = pol
        try:
            n = max(m["n_eff"] for m in solve(d)["modes"])
        except ValueError:
            continue
        if n > 3.2215:
            break
    assert n == pytest.approx(3.2225, abs=2e-4)
    mirrored = {**d, "ridge": {**d["ridge"], "angle_left_deg": 52, "angle_right_deg": 90}}
    assert max(m["n_eff"] for m in solve(mirrored)["modes"]) == pytest.approx(n, abs=1e-7)


def _gan(**settings):
    d = design.from_file(json.loads((EX / "gan_405nm_kawaguchi2016.eel.json").read_text("utf-8")))
    d["ridge"] = {**BARE, **settings}
    return d


def test_wide_ridge_is_the_one_dimensional_laser():
    d = _gan(width_um=20, etch_nm=640)
    a, b = fp.analyze(Structure.from_dict(d)), solve(d)
    assert b["n_eff"] == pytest.approx(a["n_eff"].real, abs=3e-5)
    assert b["gamma"] == pytest.approx(a["gamma"], rel=0.005)
    assert b["alpha_leakage"] == pytest.approx(a["alpha_leakage"], rel=0.01)        # leakage into the GaN substrate
    assert b["n_g"] == pytest.approx(a["n_g"], rel=1e-3)


def test_both_walls_solved_together_or_by_symmetry():
    a = solve(_gan(width_um=2, etch_nm=640, angle_left_deg=75))
    b = solve(_gan(width_um=2, etch_nm=640, angle_left_deg=75, angle_right_deg=75.00001))
    for k in ("n_eff", "gamma", "alpha_leakage"):
        assert a[k] == pytest.approx(b[k], rel=1e-4)


def test_gain_loss_and_metal():
    """Gamma is the derivative of the modal gain, and Poynting's theorem accounts for all loss of a bound mode."""
    lay = lambda a: [layer("Clad", 3.17, 1500, alpha=20), layer("Core", 3.35, 300, True, alpha=a), layer("Lower", 3.17, 3000, alpha=5)]
    kw = dict(width_um=2, etch_nm=1400, angle_left_deg=80, insulator={"material": "SiO2", "thickness_nm": 150}, metals=[{"material": "Au", "thickness_nm": 200}],
              opening_um=1.0)
    r = [solve(guide(lay(a), 3.17, 1550, **kw)) for a in (0, 10)]
    assert abs(r[0]["alpha_leakage"]) < 0.02 * r[0]["alpha_i"]
    assert r[1]["alpha_i"] - r[0]["alpha_i"] == pytest.approx(10 * (r[0]["gamma"] + r[0]["gamma"] / r[0]["overlap_pumped"] * r[0]["overlap_idle"]), rel=1e-3)
    assert sum(x["alpha_cm"] for x in r[0]["layers"]) == pytest.approx(r[0]["alpha_absorption"])
    assert next(x for x in r[0]["layers"] if x["name"] == "Au")["alpha_cm"] > 0


def test_geometry():
    s = lambda **k: ridge.Ridge(Structure.from_dict(_gan(**{"etch_nm": 600, **k})))
    g = s(width_um=2, angle_left_deg=60)
    assert g.floor_width == pytest.approx(2000 + 2 * 600 / np.tan(np.radians(60)))
    g = s(width_um=2, width_at="floor", angle_left_deg=60)
    assert g.floor_width == pytest.approx(2000) and g.pumped_width() == pytest.approx(2000)
    assert s(width_um=2, angle_left_deg=100).floor_width < 2000                    # undercut
    # the insulator is as thick across a tilted wall as on the floor
    g = s(width_um=2, angle_left_deg=60, insulator={"material": "SiO2", "thickness_nm": 200})
    assert (g.wall(1, -300, 200) - g.wall(1, -300)) * np.sin(np.radians(60)) == pytest.approx(200)
    for bad in (dict(width_um=-1), dict(width_um=2, etch_nm=1e5), dict(width_um=0.3, width_at="floor", angle_left_deg=45), dict(width_um=2, angle_left_deg=5)):
        with pytest.raises(ValueError):
            s(**bad)


def test_contact_opening():
    s = lambda **k: ridge.Ridge(Structure.from_dict(_gan(**{"etch_nm": 600, "width_um": 2, **k})))
    ti, au = {"material": "Ti", "thickness_nm": 20}, {"material": "Au", "thickness_nm": 300}
    ox = {"material": "SiO2", "thickness_nm": 200}
    # titanium keeps its thickness on the contact, and gold fills the rest
    g = s(insulator=ox, metals=[ti, au])
    assert [g.in_opening(z) for z in (10, 30, 210, 500)] == [2, 3, 3, 3]
    assert [(p["name"], max(p["z"]) - min(p["z"])) for p in g.outline()["polygons"] if p.get("fill")] == [("Ti", 20), ("Au", 500)]
    assert s(insulator=ox, metals=[]).in_opening(10) == 2                           # nothing but the outside
    # the edge of an opening must not make a second column next to one that is there already
    for w in np.linspace(0.05, 2.0, 60):
        X = s(insulator=ox, metals=[ti, au], angle_left_deg=78, opening_um=w).mesh(2.5)[0]
        assert np.diff(X.real, axis=1).min() > 0.1


def test_ridge_is_saved_with_the_design():
    d = design.from_file(json.loads((EX / "inp_1550nm_6qw_ucsb1999.eel.json").read_text()))
    assert design.to_file(d)["version"] == 2                                        # designs without a ridge keep the older format
    d["ridge"] = {"enabled": True, "width_um": 3, "angle_left_deg": 80}
    f = json.loads(json.dumps(design.to_file(d)))
    assert f["version"] == 3 and design.from_file(f)["ridge"] == d["ridge"]


def test_weakly_held_lateral_mode_is_listed():
    """The seven-well offset laser holds a second lateral mode from about 4.0 um (effective-index cutoff), first with little light in the ridge."""
    d = design.from_file(json.loads((EX / "inp_1550nm_7qw_offset_ucsb2006.eel.json").read_text()))
    orders = lambda w: [m["order"] for m in solve({**d, "ridge": {"width_um": w}})["modes"]]
    assert orders(3) == [0] and orders(4.4) == [0, 1]


@pytest.mark.parametrize("etch, idle, g_th", [(620, 0, 1700), (450, 0, 2000), (620, 17100, 1900), (450, 17100, 5200)])
def test_published_narrow_ridge_laser(etch, idle, g_th):
    """Threshold gain of the 1.5 um GaN ridges that Redaelli (dissertation, TU Berlin 2013, Sec. 4.5.2, models A and B without
    antiguiding) calculated with a commercial 2D solver. The 4000 cm^-1 of model B fills the whole active region there, 17100 only the wells."""
    d = design.from_file(json.loads((EX / "gan_440nm_4qw_ridge_fbh2015.eel.json").read_text()))
    d["ridge"].update(etch_nm=etch, unpumped_alpha_cm=idle, spreading=False, antiguiding=False)
    assert solve(d)["g_th"] == pytest.approx(g_th, rel=0.03)


def test_every_mode_from_one_solution():
    d = json.loads((EX / "inp_1550nm_7qw_offset_ucsb2006.eel.json").read_text())
    d = {**design.from_file(d), "ridge": {"width_um": 5}}
    every = ridge.analyze(Structure.from_dict(d), grid=(21, 21), every=True)
    assert [r["lateral_mode"] for r, _, _ in every] == [0, 1]
    d["cavity"]["lateral_mode"] = 1
    assert every[1][0]["g_th"] == pytest.approx(solve(d)["g_th"])


def narrow(**ridge_settings):
    d = design.from_file(json.loads((EX / "gan_440nm_4qw_ridge_fbh2015.eel.json").read_text()))
    d["ridge"].update(ridge_settings)
    return d


def test_published_threshold_with_spreading_and_antiguiding():
    """Redaelli, dissertation, Sec. 4.5.2, model D, deep ridge: threshold gain 2000 cm^-1 and 96 mA (90 to 110 mA measured)."""
    r = solve(narrow())
    assert r["g_th"] == pytest.approx(2000, rel=0.08)
    t = r["active_model"]["threshold"]
    assert 90 < t["I_th_mA"] < 110 and 0.2 < t["I_side_mA"] / t["I_th_mA"] < 0.5
    assert r["gain_curve"][0][1] == pytest.approx(-1, abs=1)                       # Fig. 4.15
    assert r["g_th"] * r["gamma"] == pytest.approx(r["alpha_i"] + r["alpha_m"], rel=1e-3)


def test_antiguiding_can_prevent_lasing():
    """Same source, Fig. 4.11, shallow ridge with R = 10 and nothing else: the modal gain peaks near 40 cm^-1 at about 1900 cm^-1."""
    r = solve(narrow(etch_nm=450, spreading=False, alpha0_cm=0, unpumped_alpha_cm=0))
    g, top = max(r["gain_curve"], key=lambda p: p[1])
    assert r["g_th"] is None and r["no_threshold"] and "active_model" not in r
    assert top + 0.4 == pytest.approx(37, abs=5) and 1200 < g < 2300
    assert any("does not reach threshold" in w for w in r["warnings"])


def test_followed_mode_equals_a_new_solution():
    """The mode followed to a changed permittivity is a mode of a cross-section built with that permittivity."""
    import numpy as np
    from eel_sim.fem2d import CrossSection, Follow
    x, z = np.meshgrid(np.linspace(0, 3000, 11), np.linspace(-1500, 1500, 11))
    n = np.full((10, 10), 3.2)
    n[4:6, :3] = 3.4
    eps = np.repeat((n ** 2)[:, :, None], 3, 2).astype(complex)
    cs = CrossSection(x, z, eps, 1550, "magnetic")
    m = cs.solve(3.3, 2, keep=True)[0]
    core, side = np.flatnonzero(n.ravel() == 3.4), np.array([43, 53])
    f = Follow(cs, m, [core, side])
    d = np.array([-0.2 - 0.05j, 0.1 + 0.02j])
    ne = f.to(d / 2) and f.to(d)
    new = eps.reshape(-1, 3).copy()
    new[core] += d[0]
    new[side] += d[1]
    ref = min(CrossSection(x, z, new.reshape(eps.shape), 1550, "magnetic").solve(ne, 2), key=lambda q: abs(q.n_eff - ne))
    assert abs(ne - ref.n_eff) < 1e-8
    assert np.allclose(f.mode().weight, ref.weight, atol=1e-4)


def test_no_side_current_when_the_wells_are_etched_away():
    a, b = (solve(narrow(etch_nm=760, spreading=on, antiguiding=False)) for on in (True, False))
    assert "side" not in a and a["g_th"] == pytest.approx(b["g_th"], rel=2e-3)
    assert a["active_model"]["threshold"]["I_th_mA"] == pytest.approx(b["active_model"]["threshold"]["I_th_mA"], rel=2e-3)


def buried(**settings):
    d = design.from_file(json.loads((EX / "inp_1550nm_6qw_ucsb1999.eel.json").read_text()))
    d["ridge"] = {"kind": "buried", "width_at": "active", "width_um": 1.5, **settings}
    return d


@pytest.mark.parametrize("pol, published", [("TE", (3.260576, 2.988327)), ("TM", (3.205623, 2.990338))])
def test_buried_waveguide_against_published_finite_elements(pol, published):
    """Core of 1.0 x 0.6 um and index 3.5 inside SiO2 (1.444), 1550 nm: COMSOL values in Table 2 of arXiv:2604.12014."""
    layer = lambda n, t, typ="undoped": dict(name="x", material="Generic", index_mode="fixed", n_real=n, thickness=t, thickness_unit="nm", layer_type=typ)
    d = buried(width_um=1.0, cover_nm=2000, etch_nm=2600, metals=[], fill={"material": "SiO2"})
    d.update(top=layer(1.0, 0), stack=[layer(1.444, 2000), layer(3.5, 600, "active"), layer(1.444, 2000)], substrate=layer(1.444, 0), design_wavelength=1550)
    d["cavity"]["polarization"] = pol
    out = ridge.analyze(Structure.from_dict(d), grid=(5, 5), refine=2, every=True)
    assert [r["n_eff"] for r, _, _ in out[:2]] == pytest.approx(published, abs=1e-4)


def test_wide_buried_mesa_is_the_slab():
    from eel_sim import fabry_perot
    d = buried(width_um=12)
    r, s = solve(d), fabry_perot.analyze(Structure.from_dict(d))
    assert abs(r["n_eff"] - s["n_eff"].real) < 1e-3 and r["gamma"] == pytest.approx(s["gamma"], rel=2e-3)
    assert abs(r["alpha_leakage"]) < 1e-3


def test_buried_mesa_details():
    a, b = solve(buried(angle_left_deg=75)), solve(buried(angle_left_deg=75, angle_right_deg=75.001))
    assert a["n_eff"] == pytest.approx(b["n_eff"], abs=2e-6)                      # half and whole cross-section
    pn = solve(buried(fill={"material": "InP", "blocking": "pn", "lower_nm": 700, "doping": 1e18}))
    assert [L["name"] for L in pn["layers"] if L["kind"] == "regrown"] == ["p-type blocking layer", "n-type blocking layer"]
    assert pn["alpha_absorption"] > solve(buried())["alpha_absorption"] + 0.5
    assert solve(buried(spreading=True))["g_th"] == pytest.approx(solve(buried())["g_th"])
    with pytest.raises(ValueError, match="must hold all the wells"):
        ridge.Ridge(Structure.from_dict(buried(cover_nm=3000)))


def test_buried_template_against_coated_lasers():
    """Tsang et al., Appl. Phys. Lett. 59, 3084 (1991): the curve is fitted to uncoated lasers; one facet at 85% is not in the fit (6.2 mA)."""
    d = design.from_file(json.loads((EX / "inp_1300nm_8qw_buried_att1991.eel.json").read_text()))
    d["cavity"].update(R2=0.85)
    r = solve(d)
    assert r["alpha_i"] == pytest.approx(11.5, abs=0.1)
    assert r["active_model"]["threshold"]["I_th_mA"] == pytest.approx(6.2, rel=0.1)
