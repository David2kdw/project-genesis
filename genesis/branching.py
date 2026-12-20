"""Fresh-target envelope for a uniform library of independent episodes."""
from __future__ import annotations

from math import exp, expm1, fsum

import numpy as np
from scipy.optimize import brentq

from .chain import positive
from .finite import integer


def offspring(profiles, rate):
    """Vector of conditional Poisson means, before transit and blocking."""
    positive(rate,zero=True)
    if not profiles:
        raise ValueError("empty profile library")
    values = np.asarray([rate*p.mass for p in profiles])
    if not np.all(np.isfinite(values)):
        raise ValueError("nonfinite offspring intensity")
    return values


def potential(profiles, rate, depth):
    """Eventual fresh-target survival and chance to reach given generation."""
    integer(depth,"generation",0)
    x = offspring(profiles,rate)
    mean = float(x.mean())

    def next_chance(q):
        return float(-np.expm1(-x*q).mean())

    # Continuous extension at zero avoids the trivial fixed point.
    def root(q):
        return next_chance(q)/q-1 if q>0. else mean-1

    survival = float(brentq(root,0.,1.,xtol=1e-15)) if mean>1 else 0.
    finite = 1.
    for _ in range(depth):
        finite = next_chance(finite)
    return dict(attempt_mean=mean,attempt_variance=float(mean+x.var()),
                no_launch=float(np.exp(-x).mean()),tree_survival=survival,
                tree_depth=finite)


def discounted(profiles, rate, r, delay=0.):
    """Expected discounted births with fixed delay, before transport failures."""
    positive(rate,zero=True)
    positive(r,zero=True)
    positive(delay,zero=True)
    if not profiles:
        raise ValueError("empty profile library")
    if not r:
        return float(offspring(profiles,rate).mean())
    return rate*exp(-r*delay)*fsum(
        (p.weights[i] if p.weights else 1.)*exp(-r*a)*(-expm1(-r*(b-a))/r)
        for p in profiles for i,(a,b) in enumerate(p.launch)
    )/len(profiles)


def malthus(profiles, rate, delay=0.):
    """Nonnegative growth scale for the fixed-delay, fresh-target model.

    Returns zero as a convention for mean offspring <= 1. This is not a
    fit to finite populations, and makes no prediction of their extinction time.
    """
    if discounted(profiles,rate,0.,delay)<=1.:
        return 0.
    high = 1.
    while discounted(profiles,rate,high,delay)>=1.:
        high *= 2
    return float(brentq(lambda r:discounted(profiles,rate,r,delay)-1.,0.,high))
