"""Fluence-to-dose conversion coefficients.

Values are read from ``data/lspbf/RESPONSE_FUNCTION`` (LSPBF v2, CC BY-SA 4.0),
which gives, per unit photon fluence:

* ``air_kerma``  K_a/Phi       pGy cm^2   ICRP Publication 74 (1996)
* ``h10``        H*(10)/Phi    pSv cm^2   ICRP Publication 74 (1996)
* ``exposure``   X/Phi         from NIST SRD 126 mu_en/rho of air (LSPBF)
* ``effective_iso`` E/Phi       pSv cm^2   ICRP Publication 116 (2010), ISO geometry
  (identified from the values: 3.25 at 1 MeV is the ISO column of ICRP 116
  Table A.1, corrigenda 2015; AP would be 4.49)

The ICRP 74 air-kerma column is checked against E * (mu_en/rho)_air from
NIST SRD 126 in tests/test_dose.py. Interpolation is log-log in energy.
"""
from __future__ import annotations

import os

import numpy as np

from .xsdata import DATA_DIR, loglog_interp

RESPONSE_FILE = os.path.join(DATA_DIR, "lspbf", "RESPONSE_FUNCTION")

_KEYS = {
    "Exposure": "exposure",
    "Effective Dose": "effective_iso",
    "Air Kerma": "air_kerma",
    "Ambient Dose Equivalent": "h10",
    "Directional Dose Equivalent": "hp007",
}

UNITS = {
    "air_kerma": "pGy cm^2",
    "h10": "pSv cm^2",
    "effective_iso": "pSv cm^2",
    "hp007": "pSv cm^2",
    # unit inferred, not stated in the file: X/Phi = (K_col/Phi) / (W/e) with
    # W/e = 33.85 J/C reproduces the column to 0.1 % (tests/test_dose.py)
    "exposure": "pC kg^-1 cm^2",
}

# MeV -> J and the unit conversions used for doses below
MEV_TO_J = 1.602176634e-13


def _parse(path=RESPONSE_FILE):
    tables = {}
    with open(path) as fh:
        lines = [ln.strip() for ln in fh if ln.strip()]
    k = 0
    while k < len(lines):
        if lines[k].startswith("Flux to"):
            key = next(v for s, v in _KEYS.items() if s in lines[k])
            n = int(lines[k + 1].split("=")[1])
            rows = np.array([[float(x) for x in lines[k + 2 + j].split()] for j in range(n)])
            tables.setdefault(key, rows)  # the file lists H*(10) twice; keep the first
            k += 2 + n
        else:
            k += 1
    return tables


_TABLES = _parse()


def table(quantity: str):
    """(energy MeV, coefficient) arrays of one quantity."""
    a = _TABLES[quantity]
    return a[:, 0], a[:, 1]


def coefficient(E, quantity="h10"):
    """Fluence-to-dose coefficient at energy E (MeV); see UNITS for units."""
    e, c = table(quantity)
    E = np.asarray(E, dtype=float)
    if np.any(E < e[0] * (1 - 1e-12)) or np.any(E > e[-1] * (1 + 1e-12)):
        raise ValueError(f"{quantity}: energy outside {e[0]}-{e[-1]} MeV")
    return loglog_interp(E, e, c)


def kerma_from_mu_en(E, mu_en_rho):
    """Air kerma per fluence, pGy cm^2, from E (MeV) and (mu_en/rho)_air (cm^2/g).

    K/Phi = E * mu_en/rho, converted MeV/g -> Gy (x 1.602e-10) -> pGy (x 1e12).
    """
    return np.asarray(E) * np.asarray(mu_en_rho) * MEV_TO_J * 1e3 * 1e12
