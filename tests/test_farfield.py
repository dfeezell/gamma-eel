"""Far field (farfield.py) against closed forms, measured lasers and the authors' own calculations."""
import json
from pathlib import Path

import numpy as np
import pytest

from eel_sim import design, fabry_perot, farfield, ridge, slab
from eel_sim.structure import Structure

EX = Path(__file__).resolve().parents[1] / "examples"


def example(name):
    return design.from_file(json.loads((EX / f"{name}.eel.json").read_text("utf-8")))


def vertical(d):
    s = Structure.from_dict(d)
    return farfield.vertical(fabry_perot.analyze(s)["mode"], s.design_wavelength)


def test_wide_gaussian_beam():
    """A wide Gaussian of 1/e^2 radius w spreads by a full 1/e^2 angle of 2 lambda / (pi w)."""
    lam, wx, wz = 1000.0, 8000.0, 5000.0
    x, z, k0 = np.linspace(-25000, 25000, 401), np.linspace(-20000, 20000, 321), 2 * np.pi / 1000
    E = np.exp(-(x / wx) ** 2)[None, :] * np.exp(-(z / wz) ** 2)[:, None]
    f = farfield.pattern(k0 * x, k0 * z, (E, 0 * E), 3.2, 3.2 ** 2)
    for cut, w in (("lateral", wx), ("vertical", wz)):
        assert f[cut]["e2_deg"] == pytest.approx(np.degrees(2 * lam / (np.pi * w)), rel=0.01)


@pytest.mark.parametrize("pol", ["TE", "TM"])
def test_exact_integral_against_the_sampled_field(pol):
    m = slab.modes([3.17, 3.3, 3.5, 3.3, 3.17], [150, 80, 150], 1550, pol, points=40000)[0]
    f = farfield.vertical(m, 1550)
    s, k0 = np.sin(np.radians(f["theta"][::60])), 2 * np.pi / 1550
    q = k0 * np.sqrt(m.n_eff.real ** 2 - 3.17 ** 2)
    u = m.u / m.n ** 2 if pol == "TM" else m.u
    F = np.array([np.trapezoid(u * np.exp(1j * k0 * a * m.z), m.z) + u[-1] * np.exp(1j * k0 * a * m.z[-1]) / (q - 1j * k0 * a)
                  + u[0] * np.exp(1j * k0 * a * m.z[0]) / (q + 1j * k0 * a) for a in s])
    c, ne = np.sqrt(1 - s ** 2), m.n_eff.real
    if pol == "TE":
        I = np.abs(F * c / (ne + c)) ** 2
        assert I / I.max() == pytest.approx(f["I"][::60], abs=2e-4)
    else:                                                # the mode's admittance is close to n_eff
        # air: E_t = c H, full field E_t / c, and the angular factor c of a radiated wave cancels that 1 / c
        I = np.abs(F * c / (ne * c + 1)) ** 2
        assert (I / I.max())[1:-1] == pytest.approx(f["I"][::60][1:-1], abs=0.01)


@pytest.mark.parametrize("d_co, d_cl, measured", [(750, 700, 34), (1000, 500, 26), (1200, 400, 21), (1500, 350, 18), (2000, 300, 15)])
def test_808_nm_lasers(d_co, d_cl, measured):
    """Knauer et al., Semicond. Sci. Technol. 20, 621 (2005), Table 1."""
    d = example("gaas_808nm_1qw_fbh2005")
    st = d["stack"]
    st[1]["thickness"] = st[5]["thickness"] = d_cl
    st[2]["thickness"] = st[4]["thickness"] = d_co
    assert vertical(d)["fwhm_deg"] == pytest.approx(measured, rel=0.11)


def test_1150_nm_laser():
    """Erbert et al., IEEE J. Sel. Topics Quantum Electron. 11, 1217 (2005): 20 degrees, and 35 with 95% of the power."""
    f = vertical(example("gaas_1150nm_2qw_fbh2005"))
    assert f["fwhm_deg"] == pytest.approx(20, abs=1) and f["power95_deg"] == pytest.approx(35, abs=4)


@pytest.mark.parametrize("pol", ["TE", "TM"])
def test_wide_mesa_has_the_vertical_far_field_of_the_stack(pol):
    d = example("inp_1550nm_6qw_ucsb1999")
    d["cavity"]["polarization"] = pol
    one = vertical(d)
    d["ridge"] = {"kind": "buried", "width_at": "active", "width_um": 12, "cladding_nm": 3000}
    two = ridge.analyze(Structure.from_dict(d), grid=(5, 5))[0]["far_field"]
    assert two["vertical"]["fwhm_deg"] == pytest.approx(one["fwhm_deg"], abs=0.5)
    assert np.max(np.abs(two["vertical"]["I"] - one["I"])) < 0.015
    assert two["lateral"]["I"] == pytest.approx(two["lateral"]["I"][::-1], abs=1e-6)


def test_deep_gan_ridge():
    """Redaelli, dissertation, TU Berlin (2013): lateral width 14.6 degrees calculated, 12.6 measured."""
    r = ridge.analyze(Structure.from_dict(example("gan_440nm_4qw_ridge_fbh2015")), grid=(5, 5))[0]
    assert r["far_field"]["lateral"]["fwhm_deg"] == pytest.approx(14.6, abs=0.6)
