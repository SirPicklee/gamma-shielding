"""Point-isotropic buildup factors.

Three representations:

* ``GPBuildup``      geometric-progression (G-P) fitting function of
                      ANSI/ANS-6.4.3-1991 (Harima et al.); coefficients b, c, a, X_k, d.
* ``TaylorBuildup``  Taylor double exponential, B = A e^(-a1 x) + (1 - A) e^(-a2 x).
* ``TableBuildup``   tabulated B(E, x) from the LSPBF v2 Monte Carlo database
                      (infinite medium), interpolated with ln B linear in depth
                      and in ln E, as recommended in the LSPBF README.

x is the penetration depth in mean free paths. Which attenuation
coefficient defines the mean free path is part of the data set:
ANS-6.4.3 counts mfp without coherent scattering (its buildup factors were
computed without coherent scattering and with free-electron Compton
scattering). ``mfp_coherent`` on each object records the convention.
"""
from __future__ import annotations

import os
from dataclasses import dataclass

import numpy as np

from .xsdata import DATA_DIR

_TANH2 = np.tanh(-2.0)


@dataclass
class GPBuildup:
    """G-P buildup at one energy (ANS-6.4.3 form, valid to 40 mfp)."""

    b: float
    c: float
    a: float
    Xk: float
    d: float
    mfp_coherent: bool = False
    x_max: float = 40.0

    def K(self, x):
        x = np.asarray(x, dtype=float)
        return (self.c * x ** self.a
                + self.d * (np.tanh(x / self.Xk - 2.0) - _TANH2) / (1.0 - _TANH2))

    def __call__(self, x):
        x = np.asarray(x, dtype=float)
        if np.any(x > self.x_max * (1 + 1e-9)):
            raise ValueError(f"G-P form is fitted only up to {self.x_max} mfp")
        K = self.K(x)
        with np.errstate(divide="ignore", invalid="ignore"):
            geo = (K ** x - 1.0) / (K - 1.0)
        near_one = np.abs(K - 1.0) < 1e-9
        geo = np.where(near_one, x, geo)
        return 1.0 + (self.b - 1.0) * geo


@dataclass
class TaylorBuildup:
    A: float
    a1: float
    a2: float
    mfp_coherent: bool = False

    def __call__(self, x):
        x = np.asarray(x, dtype=float)
        return self.A * np.exp(-self.a1 * x) + (1.0 - self.A) * np.exp(-self.a2 * x)


def _segment_interp(x, xp, fp):
    """Linear interpolation on a grid that may contain near-duplicate points
    (absorption edges); ``fp`` may be 2-D (rows follow xp)."""
    i = np.clip(np.searchsorted(xp, x, side="right") - 1, 0, len(xp) - 2)
    t = (x - xp[i]) / (xp[i + 1] - xp[i])
    return fp[i] * (1.0 - t) + fp[i + 1] * t


BUF_FILE = os.path.join(DATA_DIR, "lspbf", "BUF_IMM_subset.csv")
_TABLE_CACHE: dict = {}


def _load_tables(path=BUF_FILE):
    if _TABLE_CACHE:
        return _TABLE_CACHE
    rows = {}
    depths = None
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.strip():
                continue
            p = ln.strip().split(";")
            if p[0] == "depths":
                depths = np.array([float(v) for v in p[3:]])
                continue
            rows.setdefault((p[0], p[1]), []).append([float(v) for v in p[2:]])
    for key, r in rows.items():
        a = np.array(r)
        a = a[np.argsort(a[:, 0], kind="stable")]
        _TABLE_CACHE[key] = (a[:, 0], depths, a[:, 1:])
    return _TABLE_CACHE


class TableBuildup:
    """LSPBF v2 infinite-medium buildup factor of one material and quantity.

    quantity: 'fluence', 'exposure', 'air_kerma' or 'h10'.
    The mfp convention of LSPBF (whether coherent scattering is counted) is not
    stated in the files; ``mfp_coherent=True`` (EPRDATA14 total mu) is an
    assumption, tested against our Monte Carlo in benchmarks/mc_buildup.py.
    """

    mfp_coherent = True

    def __init__(self, material: str, quantity: str = "h10"):
        tables = _load_tables()
        key = (quantity, material)
        if key not in tables:
            raise KeyError(f"no LSPBF table for {key}; available: {sorted(tables)}")
        self.material, self.quantity = material, quantity
        self.energy, self.depths, self.B = tables[key]
        self._lnB = np.log(self.B)
        self._lnE = np.log(self.energy)

    def __call__(self, E, x):
        """B at energy E (MeV, scalar) and depths x (mfp, array)."""
        E = float(E)
        if not (self.energy[0] <= E <= self.energy[-1]):
            raise ValueError(f"E = {E} MeV outside {self.energy[0]}-{self.energy[-1]}")
        x = np.asarray(x, dtype=float)
        if np.any(x < 0) or np.any(x > self.depths[-1]):
            raise ValueError(f"depth outside 0-{self.depths[-1]} mfp")
        row = _segment_interp(np.log(E), self._lnE, self._lnB)  # ln B at the depth grid
        return np.exp(np.interp(x, self.depths, row))
