import numpy as np
import pytest

from gshield import materials as M
from gshield import multilayer as ml
from gshield import pointkernel as pk
from gshield.sources import CO60, CS137

PROV = pk.make_buildup("lspbf", "h10")


def B(layers, E, rule):
    _, per = pk.optical_thickness(E, layers)
    return pk.multilayer_B(PROV, E, layers, per, rule)


@pytest.mark.parametrize("rule", ["last", "max", "broder"])
def test_same_material_split_equals_single_layer(rule):
    E = 1.25
    single = B([(M.CONCRETE, 40.0)], E, "last")
    split = B([(M.CONCRETE, 15.0), (M.CONCRETE, 25.0)], E, rule)
    assert split == pytest.approx(single, rel=1e-12)


def test_broder_two_layer_formula():
    E = 0.6617
    lay = [(M.LEAD, 3.0), (M.WATER, 20.0)]
    _, per = pk.optical_thickness(E, lay)
    x1, x2 = per
    ref = PROV.B(M.LEAD, E, x1) + PROV.B(M.WATER, E, x1 + x2) - PROV.B(M.WATER, E, x1)
    assert B(lay, E, "broder") == pytest.approx(float(ref), rel=1e-12)


def test_rule_ordering_lead_water():
    E = 1.332
    lw = [(M.LEAD, 5.0), (M.WATER, 30.0)]
    wl = [(M.WATER, 30.0), (M.LEAD, 5.0)]
    assert B(lw, E, "last") > B(wl, E, "last")  # water last builds up more
    assert B(wl, E, "max") >= B(wl, E, "broder") >= B(wl, E, "last")


def test_unknown_rule():
    with pytest.raises(ValueError):
        B([(M.LEAD, 1.0), (M.WATER, 1.0)], 1.0, "kalos")


def test_tvl_of_pure_exponential():
    mu = 0.3
    f = lambda t: np.exp(-mu * t)  # noqa: E731
    tv = ml.tenth_value_layers(f, 3)
    np.testing.assert_allclose(tv, np.log(10) / mu, rtol=1e-8)


def test_thickness_for_limit_hits_limit():
    lines = CO60.photon_rate(1e10)
    f = lambda t: pk.dose_rate(lines, [(M.CONCRETE, t)] if t > 0 else [], 300.0)  # noqa: E731
    t = ml.thickness_for_limit(f, 1.0 / 3.6e-3)  # 1 uSv/h expressed in pSv/s
    assert pk.usv_per_h(f(t)) == pytest.approx(1.0, rel=1e-6)
    assert ml.thickness_for_limit(f, 1e30) == 0.0


def test_cs137_lead_tvl_close_to_published():
    lines = CS137.photon_rate(1.0)
    f = lambda t: pk.dose_rate(lines, [(M.LEAD, t)] if t > 0 else [], 1000.0)  # noqa: E731
    tvl1, tvl2 = ml.tenth_value_layers(f, 2)
    assert tvl1 == pytest.approx(2.4, rel=0.05)  # CNSC booklet 2017: 24 mm
    assert tvl2 == pytest.approx(2.0, rel=0.10)  # 20 mm
