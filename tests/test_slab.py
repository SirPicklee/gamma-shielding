import numpy as np
import pytest

from gshield import materials as M
from gshield import optimize as opt
from gshield import pointkernel as pk
from gshield.slab import SlabMC
from gshield.sources import CO60


def test_uncollided_is_analytic():
    s = SlabMC(1.0, [(M.IRON, 3.0), (M.WATER, 10.0)], 10.0, 40.0)
    ref = np.exp(-(M.IRON.mu(1.0, coherent=False) * 3 + M.WATER.mu(1.0, coherent=False) * 10)) \
        / (4 * np.pi * 40.0 ** 2) * float(s.k(np.array([1.0]))[0])
    assert s.uncollided() == pytest.approx(ref, rel=2e-4)


def test_thin_slab_buildup_near_one():
    r = SlabMC(1.0, [(M.WATER, 0.05)], 10.0, 30.0).run(20_000, seed=1, batches=10)
    assert 1.0 < r.buildup < 1.01


def test_point_detector_agrees_with_disk_estimate():
    """Next-event estimate on the axis vs fluence through a 6 cm disk (expected ~2 % lower
    because of the off-axis distance and slant path)."""
    s = SlabMC(1.0, [(M.WATER, 30.0)], 10.0, 60.0, disk_radius=6.0)
    r = s.run(600_000, seed=3, batches=20)
    ratio = r.disk_col / r.dose_col
    sig = r.disk_sigma / r.dose_col
    assert abs(ratio - 0.98) < max(4 * sig, 0.03)


def test_slab_buildup_below_infinite_medium():
    """Behind a slab there is no backscatter from beyond the detector: B_slab < B_inf."""
    mat, E = M.WATER, 1.25
    t = 4 / mat.mu(E)
    r = SlabMC(E, [(mat, t)], 10.0, 10 + t + 10).run(100_000, seed=2, batches=10)
    from gshield.buildup import TableBuildup
    assert r.buildup < TableBuildup("water", "h10")(E, 4.0)


def test_detector_must_be_behind():
    with pytest.raises(ValueError):
        SlabMC(1.0, [(M.LEAD, 5.0)], 10.0, 12.0)


def test_solve_second_meets_limit():
    lines = CO60.photon_rate(3.7e11)
    limit = 10 / 3.6e-3
    t2 = opt.solve_second(lines, M.LEAD, 5.0, M.CONCRETE, 300.0, limit)
    d = pk.dose_rate(lines, [(M.LEAD, 5.0), (M.CONCRETE, t2)], 300.0, "h10", "lspbf", "broder")
    assert d == pytest.approx(limit, rel=1e-6)
