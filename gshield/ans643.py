"""ANSI/ANS-6.4.3-1991 buildup factors: G-P coefficients and tabulated values.

Data: D.K. Trubey, "New Gamma-Ray Buildup Factor Data for Point Kernel
Calculations: ANS-6.4.3 Standard Reference Data", NUREG/CR-5740
(ORNL/RSIC-49/R1), Oak Ridge National Laboratory, 1991 (OSTI ID 5441669).
Table 3 (exposure buildup), Table 4 (energy-absorption buildup), Table 5.1
(G-P coefficients), for water, air, ordinary concrete, iron and lead;
extracted by scripts/extract_ans643.py.

Conventions of the data set: mean free paths without coherent scattering,
free-electron Compton scattering, K fluorescence and bremsstrahlung included
for heavy elements. Between tabulated energies, ln B is interpolated
linearly in ln E (B computed with the G-P form at both neighbours).

Dose quantities: the exposure buildup factor is used for exposure, air
kerma and, as is common practice, H*(10) (an approximation: there is no
H*(10)-specific buildup in ANS-6.4.3).
"""
from __future__ import annotations

import csv
import os

import numpy as np

from .buildup import GPBuildup
from .xsdata import DATA_DIR

ANS_DIR = os.path.join(DATA_DIR, "ans643")
QUANTITY_MAP = {"exposure": "exposure", "air_kerma": "exposure", "h10": "exposure",
                "energy_absorption": "energy_absorption"}


def _read(name):
    with open(os.path.join(ANS_DIR, name), encoding="utf-8") as fh:
        return list(csv.DictReader(ln for ln in fh if not ln.startswith("#")))


_GP: dict = {}
_TAB: dict = {}


def gp_table(material, kind="exposure"):
    """{E: (GPBuildup, max_dev_pct)} for one material."""
    key = (material, kind)
    if not _GP:
        for k in ("exposure", "energy_absorption"):
            for r in _read(f"gp_{k}.csv"):
                gp = GPBuildup(*(float(r[c]) for c in ("b", "c", "a", "Xk", "d")))
                _GP.setdefault((r["material"], k), {})[float(r["E_MeV"])] = (gp, float(r["max_dev_pct"]))
    if key not in _GP:
        raise KeyError(f"no ANS-6.4.3 G-P data for {key}")
    return _GP[key]


def buildup_table(material, kind="exposure"):
    """{E: {depth: B}} from Table 3 (exposure) or Table 4 (energy absorption)."""
    key = (material, kind)
    if not _TAB:
        for k in ("exposure", "energy_absorption"):
            for r in _read(f"buildup_{k}.csv"):
                _TAB.setdefault((r["material"], k), {}).setdefault(float(r["E_MeV"]), {})[
                    float(r["depth_mfp"])] = float(r["B"])
    return _TAB[key]


def gp_buildup(material, E, x, kind="exposure"):
    """G-P buildup at energy E (MeV) and depth x (mfp), ln-ln interpolated in E."""
    tab = gp_table(material, kind)
    Es = np.array(sorted(tab))
    E = float(E)
    if not (Es[0] <= E <= Es[-1]):
        raise ValueError(f"E = {E} MeV outside {Es[0]}-{Es[-1]} MeV")
    i = min(np.searchsorted(Es, E, side="right") - 1, len(Es) - 2)
    e1, e2 = Es[i], Es[i + 1]
    b1, b2 = tab[e1][0](x), tab[e2][0](x)
    if E == e1:
        return b1
    t = np.log(E / e1) / np.log(e2 / e1)
    return np.exp((1 - t) * np.log(b1) + t * np.log(b2))


class ANS643Buildup:
    """Point-kernel buildup provider using the ANS-6.4.3 G-P coefficients."""

    mfp_coherent = False

    def __init__(self, quantity="h10"):
        if quantity not in QUANTITY_MAP:
            raise KeyError(f"no ANS-6.4.3 buildup for quantity {quantity!r}")
        self.kind = QUANTITY_MAP[quantity]

    def B(self, material, E, x):
        return gp_buildup(material.name, E, x, self.kind)
