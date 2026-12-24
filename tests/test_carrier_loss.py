"""Absorption by the carriers in the wells (cavity["carrier_loss"])."""
import json
import math
from pathlib import Path

import pytest

from eel_sim import design, fabry_perot, gain, ridge
from eel_sim.structure import Structure

EX = Path(__file__).resolve().parents[1] / "examples"


def example(name, extra=0.0, **loss):
    d = design.from_file(json.loads((EX / f"{name}.eel.json").read_text()))
    d["cavity"].update(alpha_extra_cm=extra, carrier_loss={"on": True, **loss})
    return d


def solve(d):
    return fabry_perot.analyze(Structure.from_dict(d))


def test_the_equation_is_solved():
    r = solve(example("inp_1550nm_6qw_ucsb1999", extra=2))
    N = 1.25 * math.exp(r["g_th"] / 2400)
    assert r["N_wells"] == pytest.approx(N, rel=1e-9)
    assert r["alpha_carriers"] == pytest.approx(r["gamma"] * 82e-18 * N * 1e18, rel=1e-9)
    assert r["gamma"] * r["g_th"] == pytest.approx(2 + r["alpha_absorption"] + r["alpha_carriers"] + r["alpha_m"], rel=1e-9)


@pytest.mark.parametrize("name, measured, within", [
    ("inp_1550nm_6qw_ucsb1999", 10, 1.5),              # Piprek 2000: k was fitted to these lasers
    ("inp_1550nm_7qw_offset_ucsb2006", 10, 1.5),       # Sysak 2006
    ("inp_1550nm_10qw_centered_ucsb2004", 26, 7)])     # Raring 2004
def test_internal_loss_of_published_lasers(name, measured, within):
    r = solve(example(name))
    assert abs(r["alpha_i"] - measured) < within


def test_off_by_default_and_saved():
    d = example("inp_1550nm_6qw_ucsb1999")
    assert design.to_file(d)["version"] == 4 and design.from_file(design.to_file(d))["cavity"]["carrier_loss"] == {"on": True}
    d["cavity"]["carrier_loss"]["on"] = False
    r = solve(d)
    assert r["alpha_carriers"] == 0 and design.to_file(d)["version"] == 2


def test_no_default_outside_its_range():
    with pytest.raises(ValueError, match="Enter the absorption coefficient"):
        solve(example("gan_412nm_3qw_mplane_ucsb2011"))
    with pytest.raises(ValueError, match="no carrier-density fit"):
        solve(example("gan_412nm_3qw_mplane_ucsb2011", k_cm2=1e-17))
    with pytest.raises(ValueError, match="do not reach threshold"):
        solve(example("inp_1550nm_5qw_offset_ucsb2004", k_cm2=1.5e-15))
    # the density fit of the gain curve itself comes first
    d = example("inp_1550nm_6qw_ucsb1999")
    d["active_region"]["curve"] = {"key": "ingaas_inp_60A_0"}
    assert gain.well_carriers(Structure.from_dict(d))["N"][0] == 2.2


def test_wide_ridge_and_the_mode_followed_to_threshold():
    d = example("inp_1550nm_6qw_ucsb1999")
    s = solve(d)
    d["ridge"] = {"kind": "buried", "width_at": "active", "width_um": 12}
    r = ridge.analyze(Structure.from_dict(d), grid=(5, 5))[0]
    assert r["alpha_carriers"] == pytest.approx(s["alpha_carriers"], rel=5e-3) and r["g_th"] == pytest.approx(s["g_th"], rel=5e-3)
    # with a negligible index change, following the mode gives the same threshold
    d["ridge"].update(width_um=3, antiguiding=True, antiguiding_factor=1e-6, alpha0_cm=0)
    a = ridge.analyze(Structure.from_dict(d), grid=(5, 5))[0]
    d["ridge"].update(antiguiding=False)
    b = ridge.analyze(Structure.from_dict(d), grid=(5, 5))[0]
    for q in ("g_th", "alpha_carriers", "N_wells", "gamma", "eta_d"):
        assert a[q] == pytest.approx(b[q], rel=3e-3)
