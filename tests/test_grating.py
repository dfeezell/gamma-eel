"""DFB lasers (grating.py) against Coldren's worked examples, an exact period-by-period calculation and a published coupling coefficient."""
import json
from pathlib import Path

import numpy as np
import pytest

from eel_sim import api, design, grating
from eel_sim.grating import Laser
from eel_sim.structure import Structure

EX = Path(__file__).resolve().parents[1] / "examples"


def example(name="inp_1550nm_6qw_ucsb1999"):
    return design.from_file(json.loads((EX / f"{name}.eel.json").read_text("utf-8")))


def gains(las, n=2):
    return [2 * q.real for q in las.modes()[:n]]


def test_no_grating_is_a_fabry_perot_laser():
    assert gains(Laser(0, 0.5, 0.6), 1)[0] == pytest.approx(np.log(1 / 0.3), rel=1e-6)


def test_uniform_and_quarter_wave_shifted():
    """Coldren et al., 2nd ed.: Eq. 6.52 for the uniform grating; Examples 3.6 and 3.7 for the shifted one with kappa L = 1 (3.1, 4.4 and 48.8 dB)."""
    a, b = Laser(1.3).modes()[:2]
    assert a.real == pytest.approx(b.real, rel=1e-6) and a.imag == pytest.approx(-b.imag, rel=1e-6)
    for q in (a, b):                                                       # sigma = -i delta tanh(sigma L), delta = i q
        g = np.sqrt(q * q + 1.3 ** 2)
        assert abs(g - q * np.tanh(g)) < 1e-7
    las = Laser(1, shift=np.pi)
    q = las.modes()
    assert q[0].imag == pytest.approx(0, abs=1e-6) and gains(las) == pytest.approx([3.1, 4.4], rel=0.02)
    assert grating.suppression(3.1, 4.4, 0.5, 0.5, 3.6, 4) == pytest.approx(48.8, abs=0.1)


def test_one_reflecting_facet():
    """Coldren Example 3.6 and Fig. 3.28: kappa L = 1. HR facet, best phase: 1.2 by the text and about 1.05 in the figure, next mode 1.8; cleaved: 1.95."""
    las = Laser(1, r2=0.9 ** 0.5)
    assert gains(las) == pytest.approx([1.07, 1.8], rel=0.02) and abs(las.modes()[0].imag) == pytest.approx(1.7, abs=0.1)
    assert gains(Laser(1, r2=0.32 ** 0.5), 1)[0] == pytest.approx(1.95, rel=0.05)


@pytest.mark.parametrize("duty, p1, p2, shift", [(0.5, 0.0, 0.0, 0.25), (0.5, 0.0, 0.0, 0.0), (0.3, 70.0, 200.0, 0.0), (0.5, 40.0, 310.0, 0.1)])
def test_against_every_period(duty, p1, p2, shift):
    """Transfer matrices through every index step of a 200 um laser between air facets, with the facets cutting the periods anywhere."""
    n, dn, L = 3.2, 0.006, 200e3
    lam0 = 1550.0
    period = lam0 / (2 * n)
    f1, f2 = p1 / 360, p2 / 360                                             # part of a period between the crest and each facet
    zs = 0.5 * L                                                            # first half: argument z / period + f1
    N = round(L / period + f1 + 2 * shift + f2)
    L = period * (N - f1 - 2 * shift - f2)
    zs = 0.5 * L

    def edges():
        out = []
        for lo, hi, off in ((0, zs, f1), (zs, L, f1 + 2 * shift)):          # crests where z / period + off is a whole number
            k = np.arange(np.floor(lo / period + off) - 1, np.ceil(hi / period + off) + 2)
            a = np.concatenate([(k - duty / 2 - off) * period, (k + duty / 2 - off) * period])
            pts = np.unique(np.concatenate([[lo, hi], a[(a > lo) & (a < hi)]]))
            mid = 0.5 * (pts[1:] + pts[:-1])
            u = (mid / period + off + 0.5) % 1 - 0.5
            out += [(d, dn if abs(v) < duty / 2 else 0.0) for d, v in zip(np.diff(pts), u)]
        return out
    cells = edges()
    assert sum(d for d, _ in cells) == pytest.approx(L)
    d, step = np.array(cells).T
    base = n - duty * dn                                                    # so that the mean index is n

    def miss(lam, a):
        """Zero at a mode: E and H carried from an outgoing wave at facet 1 to one at facet 2. a in 1/nm (power)."""
        k0 = 2 * np.pi / lam
        ns = base + step + 1j * a / (2 * k0)                                # exp(+i n k0 z): gain is a negative imaginary index
        ns = ns.conj()
        E, H = 1.0 + 0j, -1.0 + 0j
        ph = ns * k0 * d
        co, si = np.cos(ph), 1j * np.sin(ph)
        for c, s, m in zip(co, si, ns):
            E, H = c * E + s / m * H, s * m * E + c * H
        return (H - E) / abs(H + E)
    r = (n - 1) / (n + 1)
    kap = 2 * dn / lam0 * np.sin(np.pi * duty)
    q = Laser(kap * L, r, r, np.radians(p1), np.radians(p2), 4 * np.pi * shift, 0.5).modes()[0]
    # no dispersion here: delta = 2 pi n / lam - pi / period
    x = np.array([2 * np.pi * n / (np.pi / period - q.imag / L), 2 * q.real / L])
    x0, scale = x.copy(), np.array([1e-3, 1e-9])
    for _ in range(12):
        f = miss(*x)
        J = np.array([(miss(*(x + scale * e)) - miss(*(x - scale * e))) / 2 for e in np.eye(2)])
        step_ = np.linalg.solve(np.array([J.real, J.imag]), -np.array([f.real, f.imag]))
        x = x + scale * step_
        if np.max(np.abs(step_)) < 1e-5:
            break
    assert abs(miss(*x)) < 1e-6
    assert x[1] == pytest.approx(x0[1], rel=0.01) and x[0] == pytest.approx(x0[0], abs=0.01)


def stack(layers, lam, **g):
    L = lambda name, n, t, act=False: dict(name=name, material="Generic", index_mode="fixed", n_real=n, n_imag=0.0, thickness=t, thickness_unit="nm", **({"layer_type": "active"} if act else {}))
    return Structure.from_dict(dict(name="test", design_wavelength=lam, temperature=25, top=L("top", layers[0][1], 0), substrate=L("substrate", layers[-1][1], 0),
                                    stack=[L(*x) for x in layers], cavity=dict(length_um=500, grating=dict(enabled=True, **g))))


def kappa(s):
    return abs(grating.coupling(s, grating.settings(s))["kappa_cm"])


def test_coupling_of_coldrens_grating():
    """Coldren Example 8.1: 50 nm triangular grooves in a 0.3 um guide (3.37 in 3.17) at 1.55 um. The book's kappa, from the field at the
    interface, is 107 cm^-1. A square and a sinusoidal groove follow from their Fourier coefficients."""
    k = {}
    for shape in ("triangle", "sine", "rect"):
        k[shape] = kappa(stack([("above", 3.17, 3000), ("guide", 3.37, 300), ("below", 3.17, 3000)], 1550, layer="guide", depth_nm=50, shape=shape))
    assert k["triangle"] == pytest.approx(107, rel=0.04)
    assert k["rect"] / k["triangle"] == pytest.approx(np.pi / 2, rel=0.01) and k["sine"] / k["triangle"] == pytest.approx(np.pi ** 2 / 8, rel=0.01)


def test_coupling_against_the_distance_from_the_wells():
    """Wenzel et al., Proc. SPIE 5594, 110 (2004), Fig. 2 (their calculation): second-order grating in 10 nm of GaAsP between InGaP layers in the
    p-cladding, 980 nm. The InGaP thickness (10 nm here) and the indices are not given, so the size is held loosely and the decay closely."""
    clad, wg = 3.186, 3.202
    r = []
    for d, paper in ((350, 10), (450, 7.0), (550, 4.9), (650, 3.4), (750, 2.35), (850, 1.6), (950, 1.1)):
        r.append(kappa(stack([("cladding", clad, 2000), ("InGaP", 3.259, 10), ("GaAsP", 3.45, 10), ("InGaP below", 3.259, 10), ("spacer", clad, d - 250 - 28.5),
                              ("waveguide", wg, 250), ("barrier", 3.52, 10), ("well", 3.6, 7, True), ("barrier n", 3.52, 10), ("waveguide n", wg, 250), ("n-cladding", clad, 3000)],
                             980, layer="GaAsP", order=2, duty=0.25)) / paper)
    assert max(r) / min(r) < 1.04 and 0.8 < np.mean(r) < 1.4


@pytest.mark.parametrize("base", [False, True])
def test_the_whole_laser_and_the_file(base):
    d = example()
    d["cavity"].update(length_um=500, grating=dict(enabled=True, layer="Outer barrier", kappa_cm=20, R1=0, R2=0))
    f = design.to_file(d)
    assert f["version"] == 6 and design.to_file(design.from_file(f)) == f
    b = None
    if base:
        b = json.loads(api.run_analysis(json.dumps(d)))["results"]
        b["gamma"] *= 0.5
        b["n_eff"] = b["n_eff"][0] if isinstance(b["n_eff"], list) else b["n_eff"]
    o = json.loads(api.run_dfb(json.dumps(d), json.dumps(b)))["dfb"]
    r = o["results"]
    assert r["kL"] == pytest.approx(1) and r["alpha_m"] == pytest.approx(3.05 / 0.05, rel=0.01) and r["wavelength"] == pytest.approx(d["design_wavelength"], abs=1e-6)
    assert r["g_th"] == pytest.approx((r["alpha_i"] + r["alpha_m"]) / r["gamma"]) and r["F1"] == pytest.approx(0.5) and r["two_d"] is base
    assert r["active_model"]["threshold"]["I_th_mA"] > 0
    z, P = np.array(o["profile"]["z_um"]), np.array(o["profile"]["total"])
    assert np.trapezoid(P, z) / 500 == pytest.approx(1, abs=1e-3) and max(o["spectrum"]["dB"]) > 20


def test_power_leaves_as_the_modal_gain_says():
    """Net gain integrated over the power equals what the facets let out, for reflecting facets and any phases."""
    las = Laser(1.7, 0.56, 0.95, 1.0, 2.3, np.pi / 2, 0.3)
    q = las.modes()[0]
    z = np.linspace(0, 1, 4001)
    R, S = las.field(q, z)
    out = (1 - 0.56 ** 2) * S[0] + (1 - 0.95 ** 2) * R[-1]
    assert 2 * q.real * np.trapezoid(R + S, z) == pytest.approx(out, rel=1e-3) and las.split(q) == pytest.approx((1 - 0.56 ** 2) * S[0] / out)


def test_facet_phases_and_refusals():
    d = example()
    d["cavity"]["grating"] = dict(enabled=True, layer="Outer barrier", kappa_cm=30, shift=0, R1=0.0, R2=0.9)
    p = json.loads(api.run_dfb(json.dumps(d), "null", 4))["dfb"]["phases"]
    M = np.array(p["margin_cm"])
    assert np.allclose(M, M[0], atol=1e-6) and M.max() > M.min() + 1         # the phase of an AR facet does not matter
    for change, text in ((dict(layer="nothing", kappa_cm=None), "no layer named"), (dict(depth_nm=30, kappa_cm=None), "cut into the wells"), (dict(shape="round"), "shape")):
        q = json.loads(json.dumps(d))
        q["cavity"]["grating"].update(change)
        assert text in json.loads(api.run_dfb(json.dumps(q)))["error"]
