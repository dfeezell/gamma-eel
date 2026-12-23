"""Slab-mode solver (eel_sim/slab.py) against exact results."""
import math

import numpy as np
import pytest

from eel_sim import slab


def symmetric_slab(n1, n2, d, lam, pol):
    """Fundamental even mode of a symmetric slab: tan(h d/2) = r p/h, r = 1 (TE) or n1^2/n2^2 (TM), by bisection."""
    k0 = 2 * math.pi / lam
    r = 1.0 if pol == "TE" else (n1 / n2) ** 2
    def f(ne):
        h, p = k0 * math.sqrt(max(n1 ** 2 - ne ** 2, 0)), k0 * math.sqrt(max(ne ** 2 - n2 ** 2, 0))
        return h * math.sin(h * d / 2) - r * p * math.cos(h * d / 2)
    lo, hi = math.sqrt(max(n1 ** 2 - (lam / (2 * d)) ** 2, n2 ** 2)), n1          # h d/2 < pi/2
    for _ in range(200):
        m = 0.5 * (lo + hi)
        if f(m) > 0:
            lo = m
        else:
            hi = m
    return 0.5 * (lo + hi)


@pytest.mark.parametrize("pol", ["TE", "TM"])
@pytest.mark.parametrize("n1,n2,d,lam", [(3.59, 3.385, 200, 870), (3.52, 3.32, 100, 980), (2.52, 2.48, 300, 405)])
def test_symmetric_slab_exact(pol, n1, n2, d, lam):
    m = slab.modes([n2, n1, n2], [d], lam, pol)[0]
    assert m.n_eff.real == pytest.approx(symmetric_slab(n1, n2, d, lam, pol), abs=1e-11)
    assert abs(m.n_eff.imag) < 1e-12
    if pol == "TE":                                     # closed-form confinement factor
        k0 = 2 * math.pi / lam
        h, p = k0 * math.sqrt(n1 ** 2 - m.n_eff.real ** 2), k0 * math.sqrt(m.n_eff.real ** 2 - n2 ** 2)
        core = d / 2 + math.sin(h * d) / (2 * h)
        clad = math.cos(h * d / 2) ** 2 / p
        assert m.overlap[1] == pytest.approx(core / (core + clad), rel=1e-9)


@pytest.mark.parametrize("pol", ["TE", "TM"])
def test_splitting_layers_changes_nothing(pol):
    a = slab.modes([1, 3.32, 3.52 + 1e-5j, 3.32], [800, 150], 980, pol)[0]
    b = slab.modes([1, 3.32, 3.32, 3.52 + 1e-5j, 3.52 + 1e-5j, 3.32], [300, 500, 40, 110], 980, pol)[0]
    assert abs(a.n_eff - b.n_eff) < 1e-12


def test_uniform_loss_is_the_modal_loss():
    """The same Im(n^2) in every layer shifts n_eff^2 by exactly that amount."""
    n = np.array([3.32, 3.52, 3.32], dtype=complex)
    s = 1e-4j
    a = slab.modes(n, [150], 980)[0].n_eff
    b = slab.modes(np.sqrt(n ** 2 + s), [150], 980)[0].n_eff
    assert abs(b ** 2 - a ** 2 - s) < 1e-11


def test_te_modal_gain_is_index_weighted_overlap():
    n = [3.32, 3.40, 3.60, 3.40, 3.32]
    d, lam, g = [100, 8, 100], 980, 5.0
    k = g * 1e-7 * lam / (4 * np.pi)
    m = slab.modes(n, d, lam)[0]
    p = slab.modes([3.32, 3.40, 3.60 - 1j * k, 3.40, 3.32], d, lam)[0]
    assert -p.loss_cm(lam) / g == pytest.approx(3.60 / m.n_eff.real * m.overlap[2], rel=1e-5)


def test_leaky_mode_loss_equals_outward_flux():
    """A cladding too thin over a dense substrate: the loss must equal the flux entering the substrate,
    Im(n_eff^2) k0^2 * integral |E|^2 dz = Im(E* E') at the substrate - Im(E* E') at the top."""
    n, d, lam = [1.0, 3.32, 3.52, 3.32, 3.52], [1000, 200, 700], 980
    m = slab.modes(n, d, lam)[0]
    assert m.leaky and m.loss_cm(lam) > 0
    k0 = 2 * np.pi / lam
    sel = (m.z >= 0) & (m.z <= sum(d))
    z, u = m.z[sel], m.u[sel]
    I = np.sum(0.5 * (abs(u[1:]) ** 2 + abs(u[:-1]) ** 2) * np.diff(z))
    qb, _ = slab._q(3.52 + 0j, m.n_eff, k0)
    qt, _ = slab._q(1 + 0j, m.n_eff, k0)
    flux = qb.real * abs(u[-1]) ** 2 + qt.real * abs(u[0]) ** 2
    assert (m.n_eff ** 2).imag * k0 ** 2 * I == pytest.approx(flux, rel=2e-3)
    thick = slab.modes(n, [1000, 200, 1400], lam)[0]
    assert thick.loss_cm(lam) < 0.1 * m.loss_cm(lam)        # a thicker cladding stops the leak
