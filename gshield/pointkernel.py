"""Point-kernel dose rate from an isotropic point source behind slab shields.

For one photon line of energy E and emission rate S (photons/s), at distance r
(cm) from the source, with shields of thickness t_i along the ray:

    Phi_unc = S exp(-sum mu_i t_i) / (4 pi r^2)
    D       = k(E) * B * Phi_unc

k(E) is a fluence-to-dose coefficient (gshield.dose) and B the buildup
factor of the same quantity. The space outside the shields is treated as
vacuum (air attenuation and air scatter neglected: 1 m of air is
0.01 mfp at 662 keV).

Buildup providers
-----------------
'none'      B = 1 (uncollided dose)
'lspbf'     LSPBF v2 Monte Carlo tables (infinite medium)
'ans643'    ANS-6.4.3 G-P coefficients (when data/ans643_gp.csv is present)
or any object with ``B(material, E, x)`` and ``mfp_coherent``.
"""
from __future__ import annotations

import numpy as np

from . import dose as _dose
from .buildup import TableBuildup


class NoBuildup:
    mfp_coherent = True

    def B(self, material, E, x):
        return np.ones_like(np.asarray(x, dtype=float))


class LSPBFBuildup:
    """Buildup from the LSPBF tables; quantity follows the dose quantity."""

    mfp_coherent = TableBuildup.mfp_coherent

    def __init__(self, quantity="h10"):
        self.quantity = quantity
        self._tables = {}

    def B(self, material, E, x):
        key = material.name
        if key not in self._tables:
            self._tables[key] = TableBuildup(key, self.quantity)
        return self._tables[key](E, x)


def make_buildup(spec, quantity):
    if spec in (None, "none"):
        return NoBuildup()
    if spec == "lspbf":
        return LSPBFBuildup(quantity)
    if spec == "ans643":
        from .ans643 import ANS643Buildup
        return ANS643Buildup(quantity)
    return spec


def optical_thickness(E, layers, coherent=True):
    """sum mu_i t_i (mfp) and the per-layer values, for slabs crossed normally."""
    per = np.array([m.mu(E, coherent=coherent) * t for m, t in layers]) if layers else np.zeros(0)
    return float(per.sum()), per


def multilayer_B(provider, E, layers, per, rule="last"):
    """Buildup factor of a layered shield.

    rule = 'last'   buildup of the last (outermost) layer at the total depth
           'max'    largest single-material buildup at the total depth (conservative)
           'broder' Broder et al. (1962), see gshield.multilayer
    """
    total = per.sum()
    if len(layers) == 0 or total == 0.0:
        return 1.0
    if len(layers) == 1 or rule == "last":
        return float(provider.B(layers[-1][0], E, total))
    if rule == "max":
        return float(max(provider.B(m, E, total) for m, _ in layers))
    from .multilayer import combine  # v0.3
    return float(combine(provider, E, layers, per, rule))


def dose_rate(lines, layers, distance, quantity="h10", buildup="lspbf", rule="last"):
    """Dose rate in (coefficient unit)/s, e.g. pSv/s for quantity 'h10'.

    lines   : [(E MeV, photons/s), ...]
    layers  : [(Material, thickness cm), ...] from source side to detector side
    distance: source-detector distance (cm); must exceed the total thickness
    """
    t_total = sum(t for _, t in layers)
    if distance <= t_total:
        raise ValueError("distance must be larger than the total shield thickness")
    provider = make_buildup(buildup, quantity)
    out = 0.0
    for E, S in lines:
        x, per = optical_thickness(E, layers, coherent=provider.mfp_coherent)
        B = multilayer_B(provider, E, layers, per, rule)
        phi = S * np.exp(-x) / (4.0 * np.pi * distance ** 2)
        out += _dose.coefficient(E, quantity) * B * phi
    return out


def usv_per_h(psv_per_s):
    """pSv/s (or pGy/s) -> uSv/h (uGy/h)."""
    return psv_per_s * 3600.0 * 1e-6
