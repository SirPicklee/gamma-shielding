"""Shielding materials as mixtures of elements.

mu/rho of a mixture is the mass-fraction weighted sum of the elemental values
(Bragg additivity, NIST SRD 126 eq. 6).

Compositions and densities
--------------------------
* water, dry air, ordinary concrete: NIST SRD 126 Table 2
  (https://pml.nist.gov/PhysRefData/XrayMassCoef/tab2.html);
  the same fractions are used by LSPBF v2 (file PARAMETERS).
* iron, lead: NIST SRD 126 Table 1 densities (7.874 and 11.35 g/cm^3).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .xsdata import PARTIALS, element


@dataclass
class Material:
    name: str
    density: float  # g/cm^3
    composition: dict  # Z -> mass fraction
    note: str = ""
    _w: dict = field(default_factory=dict, repr=False)

    def __post_init__(self):
        total = sum(self.composition.values())
        if abs(total - 1.0) > 1e-3:
            raise ValueError(f"{self.name}: mass fractions sum to {total}")
        # renormalise so that rounding in the published fractions does not leak
        self._w = {Z: w / total for Z, w in self.composition.items()}

    def mu_rho(self, E, partial="total"):
        """Mass coefficient (cm^2/g) of a partial process, or the total."""
        if partial == "total":
            return sum(self.mu_rho(E, p) for p in PARTIALS[1:])
        return sum(w * element(Z).mu_rho(E, partial) for Z, w in self._w.items())

    def mu(self, E, partial="total", coherent=True):
        """Linear attenuation coefficient (1/cm).

        ``coherent=False`` leaves coherent (Rayleigh) scattering out, which
        is the convention of the ANS-6.4.3 buildup data: mean free paths
        there are counted with mu without coherent scattering.
        """
        m = self.mu_rho(E, partial)
        if partial == "total" and not coherent:
            m = m - self.mu_rho(E, "coherent")
        return self.density * m

    def mfp(self, E, coherent=True):
        """Mean free path (cm)."""
        return 1.0 / self.mu(E, coherent=coherent)

    def with_density(self, density):
        return Material(self.name, density, dict(self.composition), self.note)

    def edges(self):
        return np.unique(np.concatenate([element(Z).edges() for Z in self._w]))


WATER = Material("water", 1.0, {1: 0.111894, 8: 0.888106}, "NIST SRD 126 Table 2")

AIR = Material(
    "air", 1.205e-3, {6: 0.000124, 7: 0.755268, 8: 0.231781, 18: 0.012827},
    "dry air near sea level, NIST SRD 126 Table 2",
)

CONCRETE = Material(
    "concrete", 2.3,
    {1: 0.022100, 6: 0.002484, 8: 0.574930, 11: 0.015208, 12: 0.001266,
     13: 0.019953, 14: 0.304627, 19: 0.010045, 20: 0.042951, 26: 0.006435},
    "ordinary concrete, NIST SRD 126 Table 2",
)

# The concrete of the ANS-6.4.3 buildup data (NUREG/CR-5740 Table 6, "NBS concrete").
# Much more Ca and Fe and less H than NIST ordinary concrete. The density only
# scales lengths; buildup in mfp does not depend on it (2.3 g/cm^3 assumed).
CONCRETE_NBS = Material(
    "concrete_nbs", 2.3,
    {1: 0.0056, 8: 0.4983, 11: 0.0171, 12: 0.0024, 13: 0.0456, 14: 0.3158,
     16: 0.0012, 19: 0.0192, 20: 0.0826, 26: 0.0122},
    "NBS concrete, ANS-6.4.3 (NUREG/CR-5740 Table 6); density assumed",
)

IRON = Material("iron", 7.874, {26: 1.0}, "NIST SRD 126 Table 1 density")
LEAD = Material("lead", 11.35, {82: 1.0}, "NIST SRD 126 Table 1 density")

MATERIALS = {m.name: m for m in (WATER, AIR, CONCRETE, CONCRETE_NBS, IRON, LEAD)}


def get(name: str) -> Material:
    try:
        return MATERIALS[name.lower()]
    except KeyError:
        raise KeyError(f"unknown material {name!r}; known: {sorted(MATERIALS)}") from None
