"""Two-material shield design with the point kernel.

For a fixed source, distance and dose-rate limit, scan the thickness of the
first material and solve for the thickness of the second that just meets the
limit. Report the thinnest and the lightest (mass per unit area) designs.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

from . import pointkernel as pk


@dataclass
class Design:
    t1: float
    t2: float
    total: float  # cm
    areal_mass: float  # g/cm^2
    dose: float


def solve_second(lines, m1, t1, m2, distance, limit, quantity="h10", buildup="lspbf",
                 rule="broder", gap=None, t2_max=300.0):
    """Thickness of m2 (behind m1) that brings the dose to ``limit``."""
    def f(t2):
        lay = [(m, t) for m, t in ((m1, t1), (m2, t2)) if t > 0]
        return np.log(pk.dose_rate(lines, lay, distance, quantity, buildup, rule) / limit)
    if f(0.0) <= 0:
        return 0.0
    hi = 1.0
    while f(hi) > 0:
        hi *= 2
        if hi > t2_max:
            return np.nan
    return brentq(f, 0.0, hi, xtol=1e-5)


def scan(lines, m1, m2, distance, limit, t1_values, **kw):
    out = []
    for t1 in t1_values:
        t2 = solve_second(lines, m1, t1, m2, distance, limit, **kw)
        if np.isnan(t2):
            continue
        lay = [(m, t) for m, t in ((m1, t1), (m2, t2)) if t > 0]
        out.append(Design(t1, t2, t1 + t2, m1.density * t1 + m2.density * t2,
                          pk.dose_rate(lines, lay, distance, kw.get("quantity", "h10"),
                                       kw.get("buildup", "lspbf"), kw.get("rule", "broder"))))
    return out


def best(designs, key="total"):
    return min(designs, key=lambda d: getattr(d, key))
