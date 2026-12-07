"""Gamma-ray line data of the reference sources.

ENSDF evaluations (NNDC):
* Cs-137 (via Ba-137m): E. Browne, J.K. Tuli, Nucl. Data Sheets 108 (2007) 2173.
  661.657 keV, 85.10 photons per 100 decays; T1/2 = 30.08 y.
  The Ba K x-rays (31-37 keV, about 7 per 100 decays) are left out: they are
  absorbed in any practical shield and in source encapsulation.
* Co-60: E. Browne, J.K. Tuli, Nucl. Data Sheets 114 (2013) 1849.
  1173.228 keV (99.85 %) and 1332.492 keV (99.9826 %); T1/2 = 5.2712 y.
  https://www.nndc.bnl.gov/ensnds/60/Ni/beta_decay_1925.28_d.pdf
"""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Nuclide:
    name: str
    half_life_y: float
    lines: tuple  # ((energy MeV, photons per decay), ...)

    def photon_rate(self, activity_bq):
        """[(E, photons/s)] for a given activity."""
        return [(E, y * activity_bq) for E, y in self.lines]


CS137 = Nuclide("Cs-137", 30.08, ((0.661657, 0.8510),))
CO60 = Nuclide("Co-60", 5.2712, ((1.173228, 0.9985), (1.332492, 0.999826)))

NUCLIDES = {n.name: n for n in (CS137, CO60)}
