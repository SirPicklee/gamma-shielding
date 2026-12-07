"""Buildup factors of layered shields, and thickness design helpers.

Multilayer rules (layer 1 is nearest the source, X_n = sum_{i<=n} mu_i t_i):

* 'last'   (Blizard): B = B_N(X_N). The outer layer dominates once it is a few mfp.
* 'max'    : B = max_n B_n(X_N); conservative envelope.
* 'broder' (Broder et al., 1962):
      B = B_1(X_1) + sum_{n=2..N} [ B_n(X_n) - B_n(X_{n-1}) ]
  Each layer adds the buildup it would produce between its entry and exit depth.

The Kalos (1956) two-layer formula was planned too, but its exact published
form (correction factor, validity range) could not be confirmed from an
accessible source, so it is not implemented.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq


def broder(provider, E, layers, per):
    X = np.cumsum(per)
    B = float(provider.B(layers[0][0], E, X[0]))
    for n in range(1, len(layers)):
        m = layers[n][0]
        B += float(provider.B(m, E, X[n])) - float(provider.B(m, E, X[n - 1]))
    return B


def combine(provider, E, layers, per, rule):
    if rule == "broder":
        return broder(provider, E, layers, per)
    raise ValueError(f"unknown multilayer rule {rule!r} (use 'last', 'max' or 'broder')")


# ---------------------------------------------------------------- design helpers

def attenuation(dose_fn, t):
    """D(t) / D(0) for a dose function of one thickness variable."""
    return dose_fn(t) / dose_fn(0.0)


def thickness_for_factor(dose_fn, factor, t_max=500.0):
    """Thickness at which the dose is reduced by ``factor`` (> 1)."""
    target = np.log(factor)
    d0 = dose_fn(0.0)
    f = lambda t: -np.log(dose_fn(t) / d0) - target  # noqa: E731
    hi = 0.5
    while f(hi) < 0:  # bracket by doubling, so data ranges (e.g. 100 mfp) are not exceeded needlessly
        hi *= 2.0
        if hi > t_max:
            raise ValueError(f"reduction {factor:g} not reached within {t_max} cm")
    return brentq(f, 0.0, hi, xtol=1e-7, rtol=1e-12)


def tenth_value_layers(dose_fn, n=4, t_max=500.0):
    """Successive tenth-value layers [TVL1, TVL2, ...] (cm).

    TVL1 is the first decade, which includes the buildup transient; later
    values approach the equilibrium TVL.
    """
    t = [0.0] + [thickness_for_factor(dose_fn, 10.0 ** k, t_max) for k in range(1, n + 1)]
    return list(np.diff(t))


def thickness_for_limit(dose_fn, limit, t_max=500.0):
    """Smallest thickness (cm) at which dose_fn(t) <= limit."""
    d0 = dose_fn(0.0)
    if d0 <= limit:
        return 0.0
    return thickness_for_factor(dose_fn, d0 / limit, t_max)
