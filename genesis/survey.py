"""Zero-count confidence bounds and conditional cadence response models."""
from __future__ import annotations

from math import comb, exp, expm1, fsum, isfinite
from typing import Sequence

import numpy as np
from scipy.optimize import brentq
from scipy.special import xlog1py


def _prob(x: float) -> None:
    if not 0 <= x <= 1:
        raise ValueError("expected a probability")


def _size(n: int) -> None:
    if not isinstance(n, (int,np.integer)) or n <= 0:
        raise ValueError("expected a positive integer")


def iid_upper(n: int, efficiency: float, alpha: float = .05) -> float:
    """One-sided null upper bound for independent targets. One is vacuous."""
    _size(n)
    _prob(efficiency)
    if not 0 < alpha < 1:
        raise ValueError("alpha must be strictly between zero and one")
    if not efficiency:
        return 1.
    return min(1.,-expm1(float(np.log(alpha))/n)/efficiency)


def zero(groups: Sequence[tuple[int,float]], prevalence: float) -> float:
    """Independent groups of (target count, conditional detection probability)."""
    _prob(prevalence)
    for n,q in groups:
        _size(n)
        _prob(q)
    return exp(fsum(xlog1py(n,-prevalence*q) for n,q in groups))


def invert_null(null_function, alpha: float=.05) -> float:
    """Invert a continuous nonincreasing null function on [0,1]."""
    if not 0 < alpha < 1 or not 0 <= null_function(1) <= null_function(0) <= 1+1e-12:
        raise ValueError("invalid alpha or null function")
    if null_function(0)<alpha:
        raise ValueError("even zero prevalence rejected")
    if null_function(1)>=alpha:
        return 1.
    return float(brentq(lambda f:null_function(f)-alpha,0,1,xtol=1e-15))


def cadence_all(duty: float, tau: float, width: float=5,
                spacing: float=10, k: int=3) -> dict[str,float]:
    """Stationary two-state Markov emitter, correlation time tau.

    Return probabilities of satisfying all k visits. Each visit must be
    fully lit, lit at its midpoint, or lit at any time, respectively.
    Assumes positive-length, nonoverlapping, equally spaced visits.
    """
    _prob(duty)
    _size(k)
    if not 0 < width <= spacing or not tau > 0 or not all(map(isfinite,(width,spacing,tau))):
        raise ValueError("require 0 < width <= spacing and finite positive tau")
    d = duty
    initial = np.array([1-d,d])

    def transition(t):
        p = -expm1(-t/tau)
        return np.array([[1-d*p,d*p],[(1-d)*p,1-(1-d)*p]])

    success = transition(width)
    # Remove paths staying off throughout this visit, retaining final state.
    x = width/tau
    success[0,0] = max(0.,-expm1(-d*x)+d*expm1(-x)) if d else 0.
    v = initial@success
    gap = transition(spacing-width)
    for _ in range(k-1):
        v = v@gap@success
    full = d*exp(-(1-d)*k*width/tau)*gap[1,1]**(k-1)
    mid = d*transition(spacing)[1,1]**(k-1)
    return dict(full=float(full),midpoint=float(mid),any_part=min(1.,float(v.sum())))


def joint_bounds(duty: float, k: int=3) -> tuple[float,float]:
    """Sharp bounds when k instantaneous on indicators all have that marginal."""
    _prob(duty)
    _size(k)
    return max(0.,1-k*(1-duty)),duty


def schedule_value(slots: int, lit: int, k: int) -> float:
    """Worst-case optimal probability all k distinct visited slots are lit."""
    _size(slots)
    _size(k)
    if not isinstance(lit,(int,np.integer)) or not 0 <= lit <= slots or k>slots:
        raise ValueError("invalid hit set or number of visits")
    return comb(int(lit),int(k))/comb(int(slots),int(k))
