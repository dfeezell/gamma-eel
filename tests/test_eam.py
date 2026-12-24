"""Modulators (eam.py) against exact cases, Coldren's examples and a published device."""
import copy
import json
import math
from pathlib import Path

import numpy as np
import pytest

from eel_sim import api, design, eam
from eel_sim.structure import Structure

EX = Path(__file__).resolve().parents[1] / "examples"


def device(**p):
    d = copy.deepcopy(design.from_file(json.loads((EX / "inp_1550nm_sgdbr_ucsb.eel.json").read_text("utf-8"))))
    d["cavity"]["eam"] = {"enabled": True, "length_um": 400, "gap_um": 0, "V_max": 4.5, **p}
    return Structure.from_dict(d)


def test_airy_functions():
    """Abramowitz and Stegun, Table 10.11, and the defining equation Ai'' = x Ai."""
    a, d = eam.airy(np.array([0.0, 1.0, -1.0, 6.0]))
    assert a[:3] == pytest.approx([0.355028054, 0.135292416, 0.535560883], abs=1e-8) and d[:2] == pytest.approx([-0.258819404, -0.159147441], abs=1e-8)
    x = np.linspace(-40, 12, 520001)
    a, d = eam.airy(x)
    assert np.max(np.abs(np.gradient(a, x) - d)[1:-1]) < 1e-4 and np.max(np.abs(np.gradient(d, x) - x * a)[1:-1]) < 1e-3


def test_no_field_gives_the_square_root_edge():
    E = np.arange(0.7, 1.3, 0.0015)
    a = eam.absorption(E, [0.0, 2e6], 0.9, eam.bands(0.6), urbach=5e-4)
    k = np.searchsorted(E, [0.95, 1.1])
    assert a[0][k[1]] / a[0][k[0]] == pytest.approx(math.sqrt((E[k[1]] - 0.9) / (E[k[0]] - 0.9)) * E[k[0]] / E[k[1]], rel=0.01)
    assert a[0][np.searchsorted(E, 0.88)] < 1e-3 and a[1][np.searchsorted(E, 0.88)] > 1        # the field absorbs below the gap


def test_kramers_kronig_of_an_oscillator():
    E = np.linspace(0.5, 2.5, 2001)
    f = 1e-3 / (1.2 ** 2 - E ** 2 - 0.02j * E)
    da = 2 * E * eam.Q / (eam.HBAR * eam.C0) * f.imag * 1e-2
    for i in (400, 600, 695, 900):
        assert eam.kramers_kronig(E, da, i)[0] == pytest.approx(f.real[i], rel=2e-3)


def test_coldren_example_8_6():
    """1.45 um gap, 0.3 um undoped, 0.8 V built in: 2 V add 140 cm^-1 at 1.55 um (Tanaka et al. 1993)."""
    E = np.arange(0.6, 1.6, 0.0015)
    a = eam.absorption(E, [0.8 / 3e-7, 2.8 / 3e-7], eam.HC / 1450, eam.bands(0.68))
    da = np.interp(eam.HC / 1550, E, a[1] - a[0])
    assert 140 < da < 190


def test_field_carries_the_voltage():
    s = device()
    ps = eam.dbr.passive_stack(s, "etched", None)
    f = eam.field(ps, [1.0, 4.0], 1550.0)
    assert f["F"].sum(1) * 1e-9 == pytest.approx([1.0, 4.0], rel=0.01) and f["width_nm"][1] > f["width_nm"][0]


@pytest.mark.parametrize("lam,want", [(1533, (9.5, 17.5, 33.5)), (1545, (8, 14, 25)), (1560, (6, 11, 21))])
def test_ucsb_modulator(lam, want):
    """Sysak et al., PTL 18, 1630 (2006), Fig. 3: extinction at -2, -3 and -4.5 V, and 4 GHz. Nothing is fitted."""
    r = eam.analyze(device(V_off=3), lam=lam)
    c = r["curve"]
    got = c["transmission_dB"][0] - np.interp([2, 3, 4.5], c["V"], c["transmission_dB"])
    assert got == pytest.approx(want, abs=3) and r["results"]["f3dB_GHz"] == pytest.approx(4, abs=0.5)


def test_measured_table_is_beer_lambert():
    o = eam.analyze(device(length_um=250, model="table", table=[[0, 0], [2, 92.4]], V_off=2, alpha_cm=10), lam=1550)["results"]
    assert o["insertion_dB"] == pytest.approx(10 * 0.025 * 4.343, rel=1e-3) and o["extinction_dB"] == pytest.approx(92.4 * 0.025 * 4.343, rel=1e-3)
    assert "chirp" not in o
    with pytest.raises(ValueError, match="measured range"):
        eam.settings(device(model="table", table=[[0, 0], [2, 90]], V_off=3))


def test_mach_zehnder():
    r = eam.analyze(device(type="mz", length_um=1000, alpha_cm=0, V_off=0.5), lam=1560)
    v, q = r["results"]["V_pi"], r["curve"]
    phase = 2 * math.pi / 1560e-7 * np.interp(v, q["V"], q["dn"]) * 0.1
    assert phase == pytest.approx(math.pi, rel=0.01)
    a = math.exp(-np.interp(v, q["V"], q["alpha"]) * 0.05)                 # at V_pi only the difference of the arms is left
    assert np.interp(v, q["V"], q["transmission_dB"]) == pytest.approx(20 * math.log10((math.exp(-q["alpha"][0] * 0.05) - a) / 2), abs=0.3)
    more = eam.analyze(device(type="mz", length_um=1000, r41_pm_V=1.4), lam=1560)["results"]["V_pi"]
    assert more < v


def test_light_comes_from_the_laser_and_file_version():
    s = design.from_file(json.loads((EX / "inp_1550nm_sgdbr_ucsb.eel.json").read_text("utf-8")))
    r = json.loads(api.run_eam(json.dumps(s)))
    q = r["eam"]["results"]
    assert q["laser"] == "DBR" and q["power_on_mW"] == pytest.approx(q["power_in_mW"] * 10 ** (-q["insertion_dB"] / 10))
    assert q["photocurrent_off_mA"] < q["power_in_mW"] * q["wavelength"] / eam.HC
    f = design.to_file(s)
    assert f["version"] == 9 and design.from_file(f)["cavity"]["eam"] == s["cavity"]["eam"]
