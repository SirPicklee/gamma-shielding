import numpy as np
import pytest

from gshield import dose
from gshield import materials as M
from gshield import pointkernel as pk
from gshield.buildup import GPBuildup, TableBuildup, TaylorBuildup
from gshield.sources import CO60, CS137


def test_unshielded_is_inverse_square():
    S, E, r = 1e9, 0.6617, 100.0
    d = pk.dose_rate([(E, S)], [], r, "h10", "none")
    assert d == pytest.approx(S * dose.coefficient(E, "h10") / (4 * np.pi * r ** 2), rel=1e-12)
    assert pk.dose_rate([(E, S)], [], 2 * r, "h10", "none") == pytest.approx(d / 4)


def test_uncollided_through_slab():
    E, t = 1.25, 5.0
    d0 = pk.dose_rate([(E, 1.0)], [], 100.0, "air_kerma", "none")
    d = pk.dose_rate([(E, 1.0)], [(M.LEAD, t)], 100.0, "air_kerma", "none")
    assert d / d0 == pytest.approx(np.exp(-M.LEAD.mu(E) * t), rel=1e-12)


def test_buildup_increases_dose_and_grows_with_depth():
    lines = CO60.photon_rate(1e9)
    prev = 1.0
    for t in (2.0, 5.0, 10.0):
        d_b = pk.dose_rate(lines, [(M.CONCRETE, t * 5)], 200.0, "h10", "lspbf")
        d_u = pk.dose_rate(lines, [(M.CONCRETE, t * 5)], 200.0, "h10", "none")
        assert d_b / d_u > prev
        prev = d_b / d_u


def test_distance_must_exceed_thickness():
    with pytest.raises(ValueError):
        pk.dose_rate(CS137.photon_rate(1.0), [(M.LEAD, 10.0)], 5.0)


def test_cs137_line_count_and_yield():
    assert CS137.photon_rate(1.0) == [(0.661657, 0.851)]
    assert sum(y for _, y in CO60.lines) == pytest.approx(1.998326)


# ---------- buildup forms ----------

def test_gp_properties():
    gp = GPBuildup(b=2.5, c=0.8, a=0.1, Xk=14.0, d=-0.05)
    assert gp(0.0) == pytest.approx(1.0)
    assert gp(1.0) == pytest.approx(2.5)  # B(1 mfp) = b by construction
    x = np.linspace(0, 40, 81)
    assert np.all(np.diff(gp(x)) > 0)
    with pytest.raises(ValueError):
        gp(41.0)


def test_gp_k_equal_one_limit():
    # c = 1, a = 0, d = 0 -> K = 1: B = 1 + (b - 1) x
    gp = GPBuildup(b=3.0, c=1.0, a=0.0, Xk=14.0, d=0.0)
    np.testing.assert_allclose(gp(np.array([0.0, 2.0, 7.5])), [1.0, 5.0, 16.0])
    gp2 = GPBuildup(b=3.0, c=1.0 + 1e-7, a=0.0, Xk=14.0, d=0.0)
    assert gp2(7.5) == pytest.approx(16.0, rel=1e-4)


def test_taylor():
    t = TaylorBuildup(A=10.0, a1=-0.1, a2=0.05)
    assert t(0.0) == pytest.approx(1.0)


def test_lspbf_table_grid_points():
    tb = TableBuildup("water", "h10")
    i = list(np.round(tb.energy, 6)).index(1.0)
    np.testing.assert_allclose(tb(1.0, tb.depths), tb.B[i], rtol=1e-12)
    assert tb(1.0, 0.0) == pytest.approx(1.0)


def test_lspbf_interpolation_between_points():
    tb = TableBuildup("lead", "exposure")
    b1, b2 = tb(0.6, 3.0), tb(0.8, 3.0)
    b = tb(0.6617, 3.0)
    assert min(b1, b2) < b < max(b1, b2)
    # ln B linear in depth between 2 and 3 mfp
    assert tb(0.6, 2.5) == pytest.approx(np.sqrt(tb(0.6, 2.0) * tb(0.6, 3.0)), rel=1e-12)


def test_lspbf_known_trend():
    # water builds up far more than lead at the same depth and energy
    assert TableBuildup("water", "h10")(1.0, 10.0) > 5 * TableBuildup("lead", "h10")(1.0, 10.0)
