"""The extracted ANS-6.4.3 data: OCR check and interpolation."""
import numpy as np
import pytest

from gshield import ans643 as A
from gshield import materials as M
from gshield import pointkernel as pk

MATS = ["water", "concrete", "iron", "lead", "air"]
# Rows of Table 5.1 that do not reproduce Table 4 of the same report at large
# depth although the table cells and coefficients are read correctly
# (checked on the page images): an inconsistency of the publication itself.
KNOWN_BAD = {("energy_absorption", "water", 0.06), ("energy_absorption", "iron", 0.15)}


@pytest.mark.parametrize("kind", ["exposure", "energy_absorption"])
@pytest.mark.parametrize("mat", MATS)
def test_gp_reproduces_tables_within_published_deviation(kind, mat):
    try:
        gp = A.gp_table(mat, kind)
    except KeyError:
        pytest.skip("air has only energy-absorption coefficients")
    tab = A.buildup_table(mat, kind)
    for E, (g, dev) in gp.items():
        if (kind, mat, E) in KNOWN_BAD:
            continue
        d = np.array(sorted(tab[E]))
        B = np.array([tab[E][x] for x in d])
        rel = 100 * np.abs(g(d) / B - 1)
        # printed maximum deviation + rounding of the 3-digit table
        assert np.all(rel <= dev + 0.6), (mat, kind, E, rel.max(), dev)


def test_known_bad_rows_are_really_bad():
    for kind, mat, E in KNOWN_BAD:
        g, dev = A.gp_table(mat, kind)[E]
        B40 = A.buildup_table(mat, kind)[E][40.0]
        assert abs(g(40.0) / B40 - 1) * 100 > dev + 5


def test_table_size():
    for mat in MATS:
        assert len(A.buildup_table(mat, "exposure")) >= 25


def test_interpolation_hits_grid_and_is_monotone_between():
    b06 = A.gp_buildup("water", 0.6, 10.0)
    b08 = A.gp_buildup("water", 0.8, 10.0)
    assert b06 == pytest.approx(A.gp_table("water")[0.6][0](10.0))
    b = A.gp_buildup("water", 0.6617, 10.0)
    assert min(b06, b08) < b < max(b06, b08)


def test_lead_k_edge_rows():
    t = A.gp_table("lead")
    assert 0.088 in t and 0.089 in t
    assert t[0.089][0](10.0) > 5 * t[0.088][0](10.0)  # fluorescence above the edge


def test_provider_in_point_kernel():
    lines = [(1.0, 1.0)]
    d_ans = pk.dose_rate(lines, [(M.WATER, 50.0)], 100.0, "exposure", "ans643")
    d_ls = pk.dose_rate(lines, [(M.WATER, 50.0)], 100.0, "exposure", "lspbf")
    assert d_ans == pytest.approx(d_ls, rel=0.05)  # two independent data sets, ~3.5 mfp
