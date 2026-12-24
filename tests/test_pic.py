"""Waveguide parts (lateral.py) and circuits (pic.py) against exact cases and published devices."""
import copy
import json
import math
from pathlib import Path

import numpy as np
import pytest

from eel_sim import api, design, lateral, pic
from eel_sim.fem2d import CrossSection
from eel_sim.structure import Structure

EX = Path(__file__).resolve().parents[1] / "examples"


def template(name="inp_1550nm_ring_hhi2002"):
    return design.from_file(json.loads((EX / f"{name}.eel.json").read_text("utf-8")))


def run(circuit, name="inp_1550nm_ring_hhi2002"):
    d = template(name)
    d["cavity"]["pic"] = {**circuit, "guide": circuit.get("guide") or d["cavity"].get("pic", {}).get("guide")}
    return pic.analyze(Structure.from_dict(d))


def rabus(n=3.2523, **k):
    """Rib guide of Rabus (dissertation, TU Berlin 2002, Fig. 38), with the index that gives the published n_eff 3.1984."""
    s = [1, 3.1649, n, 3.1649, n, 3.1649]
    return lateral.Guide([s, s, s], [200, 840, 20, 380], k.pop("etch", 1040), 1.8, (1550, 1545, 1555), **k)


@pytest.mark.parametrize("R,want", [(100, 3.20839502860098 + 0.003079973567691j), (200, 3.20150048006363 + 0.000271433274374j)])
def test_bent_slab(R, want):
    """A slab bent in its plane: n 3.211 in 3.1645, 1.8 um. want: numerical integration of the exact equation with an outgoing wave."""
    lam = 1550.0
    x = np.concatenate([np.linspace(-5900, -900, 12), np.linspace(-900, 900, 6)[1:], np.linspace(900, 4900, 9)[1:]]).astype(complex)
    L = 3000.0
    x = np.concatenate([x[0] - L * np.arange(5, 0, -1) / 5 * (1 + 1j * np.arange(5, 0, -1) / 5), x, x[-1] + L * np.arange(1, 6) / 5 * (1 + 1j * np.arange(1, 6) / 5)])
    X, Z = np.meshgrid(x, [0, 200.0])                                      # E upright between two electric walls: no change along z
    m = (x.real[1:] + x.real[:-1]) / 2
    n = np.where(abs(m) < 900, 3.211, 3.1645)
    # the walls sit at R ln(1 +- w / 2R) in the mapped plane
    X = X.copy()
    for k, r in ((-900, R * 1e3 * math.log(1 - 0.9 / R)), (900, R * 1e3 * math.log(1 + 0.9 / R))):
        X[:, np.argmin(abs(x - k))] = r
    cs = CrossSection(X, Z, np.repeat((n[None, :] ** 2 + 0j)[:, :, None], 3, 2), lam, "electric", radius=R * 1e3)
    got = min((q.n_eff for q in cs.solve(want.real, 4)), key=lambda v: abs(v - want))
    assert got.real == pytest.approx(want.real, abs=1e-5) and got.imag == pytest.approx(want.imag, rel=0.01)


def test_rabus_guide_and_splitter():
    """n_eff 3.1984 at 1.8 um; the 6 um wide 2x2 splitter divides evenly at 148.6 um (calculated there) or 150 to 175 um."""
    g = rabus()
    assert lateral.straight(g)["n"][0] == pytest.approx(3.1984, abs=2e-4) and not lateral.straight(g)["multimode"]
    m = lateral.mmi(g, 6.0, (-2.1, 2.1), (-2.1, 2.1))
    L = lateral.mmi_length(g, m)
    P = np.abs((m["b"] * np.exp(2j * math.pi / 1.55 * np.array([c[0] for c in m["n"]]) * L)) @ m["a"].T) ** 2
    assert 145 < L < 170 and P[0, 0] == pytest.approx(P[1, 0], rel=0.02) and 0.8 < P[:, 0].sum() < 1


def test_coupler_symmetry_and_gap():
    g = rabus()
    a, b, c = lateral.coupler(g, 0.8), lateral.coupler(g, 1.0), lateral.coupler(g, 0.8, 950)
    assert a["cross_um"] < b["cross_um"] and c["cross_um"] < 0.7 * a["cross_um"]
    assert a["even"][0] > lateral.straight(g)["n"][0] > a["odd"][0]


@pytest.mark.parametrize("kappa,loss,Lc,R,fsr,fwhm,depth", [(0.26, 1.6, 260, 200, 49, 0.04, 20), (0.5, 1.9, 150, 100, 94, 0.137, 13), (0.5, 2.1, 160, 100, 91.4, 0.12, 14), (0.5, 2.0, 150, 200, 56, 0.08, 14)])
def test_published_rings(kappa, loss, Lc, R, fsr, fwhm, depth):
    """Rabus, Sec. 5.1.2: measured spacing (GHz), width (nm) and depth (dB), with the published coupling and round-trip loss."""
    c = copy.deepcopy(pic.EXAMPLES["ring"][1])
    for p in c["parts"]:
        p.update({"coupler": {"kappa": kappa, "length_um": Lc}, "guide": {"length_um": Lc}, "bend": {"radius_um": R}}.get(p["type"], {}))
    c.update(span_nm=2.0, points=8001)
    r = run(c)
    # the coupler takes what is missing from the published loss of one round trip
    L = 2 * math.pi * R + 2 * Lc
    have = 1.27e-4 * L + sum(v for q in r["parts"] if q["name"] == "Bend" for k, v in q["notes"].items() if "dB" in k)
    c["parts"][1]["loss_dB"] = loss - have
    o = run(c)["outputs"][0]
    assert o["fsr_nm"] * 299792458 / 1550 ** 2 == pytest.approx(fsr, rel=0.03)
    assert o["fwhm_nm"] == pytest.approx(fwhm, rel=0.1) and o["contrast_dB"] == pytest.approx(depth, abs=1.0)


def test_ring_equals_the_closed_formula():
    """Coldren Example 6.6: S21 = (t - a) / (1 - t a) with the coupler's own path added."""
    c = copy.deepcopy(pic.EXAMPLES["ring"][1])
    r = run({**c, "points": 401})
    t = math.sqrt(0.7)
    amp = 10 ** (-sum((1.27e-4 * q["notes"].get("length (µm)", 0) + q["notes"].get("radiation (dB)", 0) + q["notes"].get("two joints (dB)", 0)) for q in r["parts"]) / 20) * 10 ** (-1.27e-4 * 400 / 20)
    lo, hi = ((t - amp) / (1 - t * amp)) ** 2, ((t + amp) / (1 + t * amp)) ** 2
    T = 10 ** (r["outputs"][0]["dB"] / 10) / 10 ** (-1.27e-5 * 200)
    assert T.max() == pytest.approx(hi, rel=1e-3) and T.min() > lo * 0.999 and T.min() < lo * 1.3


def test_power_is_conserved_in_a_closed_loss_free_circuit():
    g = {"width_um": 1.8, "etch_nm": 1040, "loss_dB_cm": 0.0}
    parts = [(1, "laser", 0, 0), (2, "mmi22", 0, 0, {"ideal": True}), (3, "guide", 0, 0, {"length_um": 137.0}), (4, "mirror", 0, 0, {"R": 0.4}), (5, "coupler", 0, 0, {"kappa": 0.37, "length_um": 50.0}),
             (6, "grating", 0, 0, {"kappa_cm": 60.0}), (7, "output", 0, 0), (8, "output", 0, 0), (9, "output", 0, 0)]
    c = pic._make(parts, [(1, 0, 2, 0), (2, 1, 9, 0), (2, 2, 3, 0), (3, 1, 4, 0), (4, 1, 5, 0), (2, 3, 6, 0), (6, 1, 5, 1), (5, 2, 7, 0), (5, 3, 8, 0)], guide=g, points=101)
    r = run(c)
    s = sum(10 ** (o["dB"] / 10) for o in r["outputs"]) + 10 ** (r["spectrum"]["back_dB"] / 10)
    assert s == pytest.approx(1.0, abs=1e-9) and max(abs(q["lost_mW"]) for q in r["parts"]) < 1e-9


def test_budget_adds_up_and_examples_run():
    for k in ("chain", "mzm", "adddrop"):
        r = run(copy.deepcopy(pic.EXAMPLES[k][1]) | {"points": 101}, "inp_1550nm_sgdbr_ucsb")
        q = r["results"]
        back = 10 ** (q["back_dB"] / 10) * q["power_mW"]
        assert q["power_mW"] == pytest.approx(q["out_mW"] + q["open_mW"] + back + sum(p["lost_mW"] for p in r["parts"]), rel=1e-6)
        assert q["source"]["kind"] == "DBR"


def test_mach_zehnder_filter_spacing():
    c = copy.deepcopy(pic.EXAMPLES["mzi"][1])
    for p in c["parts"]:
        if p["type"] == "mmi22":
            p["ideal"] = True
    r = run(c | {"span_nm": 20.0})
    assert r["outputs"][0]["fsr_nm"] == pytest.approx(1.55 ** 2 / (r["results"]["n_g"] * 300) * 1e3, rel=0.01)
    assert all(o["contrast_dB"] > 30 for o in r["outputs"])


def test_messages():
    ring = pic.EXAMPLES["ring"][1]
    with pytest.raises(ValueError, match="Add one laser"):
        run({**ring, "parts": ring["parts"][1:], "wires": []})
    with pytest.raises(ValueError, match="more than one connection"):
        run({**ring, "wires": ring["wires"] + [[[1, 0], [2, 0]]]})
    c = copy.deepcopy(ring)
    c["parts"][3].update(type="amplifier", gain_dB=20.0)
    assert any("lase" in w for w in run(c | {"points": 201})["results"]["warnings"])
    c = copy.deepcopy(ring)
    c["wires"].pop(1)
    assert any("open ports" in w for w in run(c | {"points": 101})["results"]["warnings"])


def test_file_version_and_api():
    d = template()
    f = design.to_file(d)
    assert f["version"] == 10 and design.from_file(f)["cavity"]["pic"] == d["cavity"]["pic"]
    r = json.loads(api.run_pic(json.dumps(d)))
    assert "pic" in r and r["pic"]["outputs"][0]["fwhm_nm"] == pytest.approx(0.040, abs=0.002)
    m = json.loads(api.pic_parts())
    assert all(k in m["limits"] or isinstance(v, bool) for p in m["parts"].values() for k, v in p.items()) and set(m["parts"]) == set(m["sides"])
