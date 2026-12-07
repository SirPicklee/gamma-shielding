"""Elemental photon interaction data (EPRDATA14) and log-log interpolation.

Source
------
Mass attenuation coefficients converted from the IAEA/LLNL EPRDATA14 library
(the photon part of EPICS2014), as distributed in LSPBF v2,
file ``MAC_EPRDATA14`` (CC BY-SA 4.0):
    P. Sun et al., Radiat. Phys. Chem. 245 (2026) 113827,
    doi:10.1016/j.radphyschem.2026.113827
    https://github.com/Pei-Sun-RSPC/LSPBF_v2  (commit c92cbdc)

``data/lspbf/MAC_EPRDATA14_subset`` keeps only the elements this project
uses, between 1 keV and 100 MeV. Units: energy in MeV, coefficients in cm^2/g.
Columns: total, photoelectric, coherent, incoherent, pair production
(nuclear + electron field).

Interpolation
-------------
Log-log in energy for each partial coefficient, segment by segment.
Absorption edges appear in the table as two rows 2e-8 MeV apart (just below
and just above the edge, e.g. 88.28999 / 88.29001 keV for the Pb K edge), so
plain segment-wise interpolation keeps the jump. Rows with an identical
energy are also handled: an energy exactly on such a pair takes the upper value.
A segment in which one end is zero (pair production near threshold,
photoelectric at high energy for hydrogen) is interpolated linearly.
"""
from __future__ import annotations

import os
from dataclasses import dataclass

import numpy as np

DATA_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")
EPRDATA14_FILE = os.path.join(DATA_DIR, "lspbf", "MAC_EPRDATA14_subset")

PARTIALS = ("total", "photo", "coherent", "incoherent", "pair")


def loglog_interp(x, xp, fp):
    """Piecewise log-log interpolation on a grid that may repeat x at edges.

    ``xp`` must be non-decreasing. Outside the grid the end values are
    extrapolated along the first/last segment.
    """
    x = np.asarray(x, dtype=float)
    xp = np.asarray(xp, dtype=float)
    fp = np.asarray(fp, dtype=float)
    i = np.searchsorted(xp, x, side="right") - 1
    i = np.clip(i, 0, len(xp) - 2)
    # a repeated energy (edge) as the left end of the last segment cannot happen
    # in practice, but guard against a zero-width segment anyway
    x1, x2 = xp[i], xp[i + 1]
    y1, y2 = fp[i], fp[i + 1]
    width = np.where(x2 > x1, x2 - x1, 1.0)
    pos = (y1 > 0) & (y2 > 0) & (x > 0) & (x2 > x1)
    with np.errstate(divide="ignore", invalid="ignore"):
        t_log = np.log(x / x1) / np.log(x2 / x1)
        y_log = np.exp(np.log(y1) + t_log * np.log(y2 / y1))
    y_lin = y1 + (x - x1) / width * (y2 - y1)
    y = np.where(pos, y_log, y_lin)
    return np.maximum(y, 0.0)


@dataclass
class ElementXS:
    """Photon mass interaction coefficients of one element (cm^2/g)."""

    symbol: str
    Z: int
    atomic_mass: float
    energy: np.ndarray  # MeV, non-decreasing, edges repeated
    table: dict  # partial name -> array (cm^2/g)

    def mu_rho(self, E, partial="total"):
        """Mass coefficient of one partial process at energy E (MeV)."""
        if partial == "total":
            # sum of partials, so that total and partials stay consistent
            return sum(self.mu_rho(E, p) for p in PARTIALS[1:])
        return loglog_interp(E, self.energy, self.table[partial])

    def edges(self):
        """Energies (MeV) at which the table has an absorption edge.

        An edge is a pair of rows closer than 1e-6 (relative) in energy.
        """
        e = self.energy
        close = np.diff(e) <= 1e-6 * e[1:]
        return np.unique(0.5 * (e[:-1][close] + e[1:][close]))


_CACHE: dict = {}


def _parse(path=EPRDATA14_FILE):
    elements = {}
    with open(path) as fh:
        lines = fh.read().splitlines()
    k = 0
    while k < len(lines):
        line = lines[k]
        if "Z =" in line:
            # the symbol is the token just before "Z =" (names can have two words,
            # e.g. "Carbon, Graphite  C  Z = 6")
            symbol = line.split("Z =")[0].split()[-1]
            Z = int(line.split("Z =")[1].split()[0])
            mass = float(line.split("RAM =")[1])
            k += 2  # skip column header
            rows = []
            while k < len(lines) and "Z =" not in lines[k]:
                if lines[k].strip():
                    rows.append([float(v) for v in lines[k].split()])
                k += 1
            a = np.array(rows)
            table = {name: a[:, j + 1] for j, name in enumerate(PARTIALS)}
            elements[Z] = ElementXS(symbol, Z, mass, a[:, 0], table)
        else:
            k += 1
    return elements


def element(Z: int) -> ElementXS:
    """Return the EPRDATA14 data of element Z (only the bundled subset)."""
    if not _CACHE:
        _CACHE.update(_parse())
    if Z not in _CACHE:
        raise KeyError(f"Z = {Z} is not in {EPRDATA14_FILE}; available: {sorted(_CACHE)}")
    return _CACHE[Z]


def available_elements():
    element(1)
    return sorted(_CACHE)
