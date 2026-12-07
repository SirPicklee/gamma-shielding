import csv
import os

import numpy as np
import pytest

from gshield import materials as M
from gshield import xsdata
from gshield.xsdata import loglog_interp

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.path.dirname(HERE), "data")


def nist_rows():
    with open(os.path.join(DATA, "nist_srd126_check.csv")) as fh:
        rows = list(csv.DictReader(ln for ln in fh if not ln.startswith("#")))
    return [(r["material"], float(r["energy_MeV"]), float(r["mu_rho"]), float(r["mu_en_rho"])) for r in rows]


def test_interp_reproduces_grid_points():
    for Z in xsdata.available_elements():
        el = xsdata.element(Z)
        e = el.energy
        # take points that are not edges (edge energies are ambiguous by design)
        ok = np.ones(len(e), bool)
        ok[1:] &= np.diff(e) > 0
        ok[:-1] &= np.diff(e) > 0
        for p in xsdata.PARTIALS[1:]:
            np.testing.assert_allclose(el.mu_rho(e[ok], p), el.table[p][ok], rtol=1e-12, atol=0)


def test_partials_sum_to_tabulated_total():
    for Z in xsdata.available_elements():
        el = xsdata.element(Z)
        s = sum(el.table[p] for p in xsdata.PARTIALS[1:])
        np.testing.assert_allclose(s, el.table["total"], rtol=1e-9)


def test_loglog_is_exact_for_power_law():
    xp = np.array([1.0, 2.0, 5.0, 10.0])
    fp = 3.0 * xp ** -2.7
    x = np.geomspace(1.0, 10.0, 50)
    np.testing.assert_allclose(loglog_interp(x, xp, fp), 3.0 * x ** -2.7, rtol=1e-12)


def test_edge_takes_upper_value_and_jumps():
    pb = xsdata.element(82)
    k_edge = pb.edges()[-1]
    assert 0.0880 < k_edge < 0.0885  # Pb K edge: 88.29 keV in EPDL (88.00 keV in NIST)
    below = pb.mu_rho(k_edge * (1 - 1e-6), "photo")
    above = pb.mu_rho(k_edge * (1 + 1e-6), "photo")
    assert above / below > 4.0  # K-edge jump ratio of lead is about 5
    assert len(xsdata.element(26).edges()) >= 1  # Fe K edge 7.1 keV


def test_pair_production_zero_below_threshold():
    for Z in (1, 8, 26, 82):
        assert xsdata.element(Z).mu_rho(1.0, "pair") == 0.0
        assert xsdata.element(Z).mu_rho(1.1, "pair") > 0.0


@pytest.mark.parametrize("mat", ["lead", "iron", "water", "concrete", "air"])
def test_against_nist_srd126(mat):
    """EPRDATA14 mixtures vs NIST SRD 126 (XCOM-based): within 1 % above 30 keV."""
    rows = [r for r in nist_rows() if r[0] == mat]
    E = np.array([r[1] for r in rows])
    ref = np.array([r[2] for r in rows])
    ours = M.get(mat).mu_rho(E)
    assert np.max(np.abs(ours / ref - 1)) < 0.01


def test_mixture_rule_matches_lspbf_parameters():
    """Our mixing of the elemental data reproduces LSPBF's own water/concrete tables."""
    path = os.path.join(DATA, "lspbf", "PARAMETERS_check.txt")
    with open(path) as fh:
        rows = [ln.split(",") for ln in fh if not ln.startswith("#")]
    for name, e, tot in rows:
        assert M.get(name).mu_rho(float(e)) == pytest.approx(float(tot), rel=2e-4)


def test_coherent_free_mu_is_smaller():
    for m in M.MATERIALS.values():
        assert m.mu(0.662, coherent=False) < m.mu(0.662)


def test_element_symbols():
    syms = {Z: xsdata.element(Z).symbol for Z in xsdata.available_elements()}
    assert syms[6] == "C" and syms[1] == "H" and syms[82] == "Pb" and syms[26] == "Fe"
