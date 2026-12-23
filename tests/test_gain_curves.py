"""Gain-curve checks carried over from GAMMA-VCSEL (tests/test_gain.py)."""
import math

import pytest

from eel_sim import gain


def test_inverse_relations_round_trip():
    for k in gain.LIBRARY:
        cv = gain.curve({"key": k})
        for fit in (cv["N"], cv["J"]):
            if fit:
                for g in (200.0, 1000.0, 2500.0):
                    assert gain.g_of_x(fit, gain.x_of_g(fit, g)) == pytest.approx(g, rel=1e-12)


def test_multiple_wells_scale_transparency_and_differential_gain():
    cv = gain.curve({"key": "gaas_algaas_80A"})
    t1 = gain.threshold(1000, 1, 8.0, cv, eta_i=1.0)
    t3 = gain.threshold(1000, 3, 8.0, cv, eta_i=1.0)
    assert t3["J_tr"] == pytest.approx(3 * t1["J_tr"])
    assert t3["J_th"] == pytest.approx(3 * t1["J_th"])


def test_n_route_with_abc_matches_coldren_example_4_8():
    """Example 4.8: 30 A +1% InGaAs, two-parameter N fit (g0N 4000, Ntr 3.3e18), C = 6e-29 cm^6/s:
    at g = 2600 cm^-1, N = 6.32e18 cm^-3 and the Auger current is 727 A/cm^2."""
    cv = {"label": "ex 4.8", "N": (3.3, 0.0, 4000), "J": None, "well_nm": 3.0, "ref": "", "tm": False}
    th = gain.threshold(2600, 1, 3.0, cv, eta_i=1.0, route="N", abc=(0, 0, 6e-29))
    assert th["N_th"] == pytest.approx(6.32e18, rel=2e-3)
    assert th["J_w"] == pytest.approx(727, rel=5e-3)


def test_fit_points_recovers_coldren_parameters():
    import numpy as np
    N = np.linspace(2, 8, 15)
    f = gain.fit_points(N, 1800 * np.log((N - 0.4) / 1.4))
    assert f["fit"] == pytest.approx((1.8, -0.4, 1800), rel=1e-8, abs=1e-8)
    J = np.linspace(60, 600, 12)
    f = gain.fit_points(J, 1100 * np.log((J - 10) / 40))
    assert f["fit"] == pytest.approx((50, -10, 1100), rel=1e-8, abs=1e-8)
    f2 = gain.fit_points(J, 1200 * np.log(J / 50), three=False)
    assert f2["two"] == pytest.approx((50, 1200), rel=1e-10)


def test_spectral_factor_shapes_and_measured():
    S, i = gain.spectral_factor({"mode": "shape", "peak_nm": 970, "fwhm_nm": 40}, 980)
    assert S == pytest.approx(1 - 0.5 * 0.25) and i["detuning_nm"] == pytest.approx(10)
    S, _ = gain.spectral_factor({"mode": "shape", "peak_nm": 970, "fwhm_nm": 40, "shape": "lorentzian"}, 990)
    assert S == pytest.approx(0.5)                     # half maximum at FWHM/2
    S, _ = gain.spectral_factor({"mode": "shape", "peak_nm": 970, "fwhm_nm": 40, "dlam_dT": 0.3, "T_ref": 23}, 980, 56.333333333)
    assert S == pytest.approx(1.0)                     # +33.3 K x 0.3 nm/K moves the peak onto the mode
    S, i = gain.spectral_factor({"mode": "measured", "lam": [950, 960, 970, 980, 990], "g": [-200, 500, 1000, 800, 0]}, 975)
    assert S == pytest.approx(0.9) and i["peak_nm"] == 970
    with pytest.raises(ValueError):
        gain.spectral_factor({"mode": "measured", "lam": [950, 960, 970], "g": [1, 2, 1]}, 980)
    assert gain.spectral_factor({"mode": "off"}, 980)[0] == 1.0


def test_wells_comparison_optimum_two_parameter():
    """Two-parameter log fit: J_th(N_w) = N_w J_tr exp(loss/(Gamma_1 N_w g_0J)); the optimum is
    N_w = loss/(Gamma_1 g_0J), where each well runs at g = g_0J (J_w = e J_tr)."""
    cv = {"label": "t", "ref": "", "N": None, "J": (100.0, 0.0, 1000.0), "well_nm": 8}
    jw = gain.well_current_function(cv, "J", 8, (0, 0, 0))
    w = gain.wells_comparison(jw, 3, 1500.0, 0.03, 1.0)
    G1, loss = 0.01, 0.03 * 1500
    assert abs(w["optimum_linear"]["n_wells"] - loss / (G1 * 1000)) < 1e-6
    assert abs(w["optimum_linear"]["g_peak_per_well"] - 1000) < 1e-3
    for t in w["thresholds"]:
        assert abs(t["J_th"] - t["n_wells"] * 100 * math.exp(loss / (G1 * t["n_wells"] * 1000))) < 1e-6 * t["J_th"]
    d = [t for t in w["thresholds"] if t["design"]][0]
    assert d["n_wells"] == 3 and abs(d["g_peak"] - 1500) < 1e-9
    # the g(N) route without A, B, C gives no current function
    assert gain.well_current_function({"N": (2, 0, 1800), "J": None}, "N", 8, (0, 0, 0)) is None
