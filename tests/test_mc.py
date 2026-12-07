import numpy as np
import pytest

from gshield import materials as M
from gshield import mc


def test_kn_total_cross_section():
    # 1 MeV: 0.2112 b per electron; low-energy limit: Thomson 0.6652 b
    assert mc.kn_sigma(1.0) == pytest.approx(0.2112e-24, rel=1e-3)
    assert mc.kn_sigma(1e-5) == pytest.approx(0.66524587e-24, rel=1e-3)
    # integral of the differential cross section equals the total
    for E in (0.05, 0.662, 3.0):
        mu = np.linspace(-1, 1, 20001)
        assert np.trapezoid(mc.kn_dsigma_dmu(E, mu), mu) == pytest.approx(mc.kn_sigma(E), rel=1e-6)


@pytest.mark.parametrize("E", [0.03, 0.662, 1.25, 8.0])
def test_kn_sampling_matches_distribution(E):
    rng = np.random.default_rng(1)
    n = 400_000
    E2, mu = mc.sample_kn(np.full(n, E), rng)
    # Compton relation between energy and angle
    np.testing.assert_allclose(E2, E / (1 + E / mc.ME * (1 - mu)), rtol=1e-12)
    edges = np.linspace(-1, 1, 41)
    h, _ = np.histogram(mu, edges)
    fine = np.linspace(-1, 1, 4001)
    cdf = np.concatenate([[0], np.cumsum((mc.kn_dsigma_dmu(E, fine[1:]) + mc.kn_dsigma_dmu(E, fine[:-1])) / 2
                                          * np.diff(fine))])
    cdf /= cdf[-1]
    expected = n * np.diff(np.interp(edges, fine, cdf))
    chi2 = np.sum((h - expected) ** 2 / expected)
    assert chi2 < 40 + 4 * np.sqrt(80)  # 40 bins: mean 39, sd ~ 9


def test_rotate_keeps_angle():
    rng = np.random.default_rng(2)
    u = mc.isotropic(5000, rng)
    mu = rng.uniform(-1, 1, 5000)
    v = mc.rotate(u, mu, rng)
    np.testing.assert_allclose(np.linalg.norm(v, axis=1), 1.0, atol=1e-12)
    np.testing.assert_allclose(np.einsum("ij,ij->i", u, v), mu, atol=1e-9)
    # pole directions
    up = np.tile([0.0, 0.0, 1.0], (10, 1))
    np.testing.assert_allclose(np.einsum("ij,ij->i", up, mc.rotate(up, np.full(10, 0.3), rng)), 0.3)


def test_xs_table_matches_material():
    t = mc.XSTable(M.LEAD)
    for E in (0.05, 0.1, 0.6617, 1.5, 5.0):
        ref = M.LEAD.mu(E, coherent=False)
        assert t(np.array([E]))[0] == pytest.approx(ref, rel=2e-4)
    assert t(np.array([1.0]), "pair")[0] == 0.0


def test_uncollided_tally_is_analytic_and_converges():
    """Surface-crossing estimate of the uncollided fluence vs exp(-mu r)/(4 pi r^2)."""
    errs = []
    for n in (20_000, 320_000):
        sim = mc.InfiniteMedium(M.WATER, 1.0, [1.0, 3.0], quantity="air_kerma", scatter=False, ww=False)
        res = sim.run(n, seed=3, batches=10)
        ana = res.analytic_unc(1.0)
        rel = res.fluence_unc / ana - 1
        errs.append(np.abs(rel).max())
        assert np.all(np.abs(rel) < 6 * 1.6 / np.sqrt(n) * np.exp(res.mfp / 2) + 0.01)
    # 16x more photons -> error ~4x smaller (loose check)
    assert errs[1] < errs[0] or errs[1] < 0.003


def test_buildup_water_one_mev_reasonable():
    """Exposure-type buildup at 1 MeV in water, 1 and 4 mfp: B ~ 2 and ~ 8 (ANS-6.4.3 order)."""
    sim = mc.InfiniteMedium(M.WATER, 1.0, [1.0, 4.0], quantity="air_kerma", xs_mode="kn")
    res = sim.run(40_000, seed=4, batches=10)
    B, sB = res.buildup()
    assert 1.8 < B[0] < 2.4
    assert 6.0 < B[1] < 10.0
    assert np.all(sB / B < 0.05)
