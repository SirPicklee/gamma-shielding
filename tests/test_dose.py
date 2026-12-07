import numpy as np
import pytest

from gshield import dose
from test_data import nist_rows


def test_icrp74_air_kerma_matches_nist_mu_en():
    """ICRP 74 K/Phi vs E*(mu_en/rho)_air from NIST SRD 126: within 0.5 %."""
    rows = [r for r in nist_rows() if r[0] == "air"]
    E = np.array([r[1] for r in rows])
    k = dose.kerma_from_mu_en(E, np.array([r[3] for r in rows]))
    ratio = dose.coefficient(E, "air_kerma") / k
    assert np.max(np.abs(ratio - 1)) < 0.005


def test_exposure_column_unit():
    """Exposure column = collision kerma / (W/e = 33.85 J/C), in pC/kg cm^2."""
    rows = [r for r in nist_rows() if r[0] == "air"]
    E = np.array([r[1] for r in rows])
    x = dose.kerma_from_mu_en(E, np.array([r[3] for r in rows])) / 33.85
    np.testing.assert_allclose(dose.coefficient(E, "exposure"), x, rtol=2e-3)


@pytest.mark.parametrize("E,value", [(0.6, 3.44), (1.0, 5.20), (1.5, 6.90)])
def test_h10_grid_points(E, value):
    # ICRP 74 Table A.21 entries as stored in the data file
    assert dose.coefficient(E, "h10") == pytest.approx(value, rel=1e-12)


def test_h10_cs137_interpolated():
    # log-log between 0.6 and 0.8 MeV
    v = dose.coefficient(0.6617, "h10")
    assert 3.44 < v < 4.38
    assert v == pytest.approx(3.44 * (0.6617 / 0.6) ** (np.log(4.38 / 3.44) / np.log(0.8 / 0.6)))


def test_out_of_range_raises():
    with pytest.raises(ValueError):
        dose.coefficient(20.0, "h10")
