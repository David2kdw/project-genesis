"""Parameters and independent elementary calculations for the two-type limit."""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from math import isfinite, log, sqrt

import numpy as np
from scipy.special import exp1

from .offer_time import constants, unit_mean
from .slow import ALPHA, C0, delay

GAP_COEFFICIENT = 9785461426875/984178734662


def scaled_slope(q):
    """Return q exp(q) E1(q). Use a large-q expansion to avoid overflow."""
    q = np.asarray(q, dtype=float)
    if np.any(q < 0) or not np.isfinite(q).all():
        raise ValueError("expected a nonnegative finite argument")
    out = np.zeros_like(q)
    small = (q > 0) & (q < 512.)
    x = q[small]
    out[small] = x*np.exp(x)*exp1(x)
    large = q >= 512.
    x = q[large]
    value = np.ones_like(x)
    for k in range(11, 0, -1):
        value = 1.-k*value/x
    out[large] = value
    return out


@lru_cache
def zero_variance():
    return constants(0.).variance


@lru_cache
def initial_delay():
    return delay("collision")[0]


@dataclass(frozen=True)
class Competition:
    c: float
    b: float
    v: float
    eta: float

    def __post_init__(self):
        if not (0 <= self.b < self.c and self.v > 0 and self.eta >= 0 and
                all(isfinite(z) for z in (self.c, self.v, self.eta))):
            raise ValueError("require 0 <= b < c, v > 0 and eta >= 0")

    @classmethod
    def limit(cls, eta):
        return cls(.5*C0, C0*ALPHA, zero_variance(), eta)

    def scalar(self, total=np.inf, *, single=False):
        """Mean absorption time for balanced (or single-sign) constant loss."""
        loss = self.c-self.b if single else self.c
        return unit_mean(total*sqrt(loss/self.v))/sqrt(self.v*loss)

    def excess(self, p, n):
        p, n = np.broadcast_arrays(p, n)
        if np.any(p < 0) or np.any(n < 0):
            raise ValueError("masses must be nonnegative")
        total = p+n
        x = (p-n)/np.where(total > 0, total, 1.)
        return (self.b/self.c)*x*x*scaled_slope(self.c*total**2/self.v)

    def drift(self, u):
        p, n = u
        total = p+n
        diff = p-n
        return np.array([-p*(self.c*total-self.b*diff)-.5*self.eta*diff,
                         -n*(self.c*total+self.b*diff)+.5*self.eta*diff])

    def entrance(self, which, t):
        """Initial p,n and approximate integrated excess skipped up to time t."""
        if not (0 < t <= .1 and self.eta*t <= .1):
            raise ValueError("need an early time")
        if which=="fair":
            w = .5/(self.c*t)
            return w, w, 0.
        if which!="aligned":
            raise ValueError("unknown entrance")
        a, cross = self.c-self.b, self.c+self.b
        y = 1./(a*t*(1+self.b*self.eta*t/cross))
        x = 1.-a*self.eta*t/cross
        return .5*y*(1+x), .5*y*(1-x), t*self.b/self.c


def rapid(which):
    """Leading excess times the exchange coefficient for the two dense starts."""
    if which not in ("aligned","fair"):
        raise ValueError("unknown entrance")
    return 2*ALPHA*log(2.) + (initial_delay() if which=="aligned" else 0.)
