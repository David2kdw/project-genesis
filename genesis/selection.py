"""Analytic examples for the completed-history sampling experiment."""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Iterable

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvals, solve

from .chain import Chain, Edge, positive
from .fate import FirstPassage


class ClosureFamily:
    """Inverse of conditioning when all loss is a common exponential clock.

    Derive K from a stopped network, restricting calculations to states from
    which the target is reachable. A designated state represents closure.
    """

    def __init__(self, f: FirstPassage, sink: str):
        if sink not in f.dead or sink not in f.chain.sinks:
            raise ValueError("closure sink must be absorbing and unable to hit")
        self.sink = sink
        self.target = f.target
        self.K = f.conditioned()
        self.viable = tuple(s for s in self.K.states if s not in f.dead and s not in f.target)
        if self.K.start not in self.viable:
            raise ValueError("start must be transient and able to hit")
        self.i = self.viable.index(self.K.start)
        self.idx = [self.K.index[s] for s in self.viable]
        self.R = self.K.Q[np.ix_(self.idx, self.idx)]
        self.b = self.K.Q[np.ix_(self.idx, [self.K.index[a] for a in f.target])].sum(axis=1)
        self.alpha = float(-eigvals(self.R).real.max())
        if not self.alpha > 0:
            raise ArithmeticError("expected strictly transient block")

    def moments(self, d: float) -> np.ndarray:
        """Exponential moments of the conditional time, in viable-state order."""
        d = positive(d, zero=True)
        if d >= self.alpha:
            raise ValueError(f"need d below the slowest decay rate {self.alpha:g}")
        x = solve(-self.R - d*np.eye(len(self.R)), self.b)
        if not np.isfinite(x).all() or x.min() < 1. - 1e-10:
            raise ArithmeticError("unstable exponential moment")
        return np.maximum(x, 1.)

    def restore(self, d: float, label: str = "window ends") -> Chain:
        m = dict(zip(self.viable, self.moments(d)))
        m.update({s: 1. for s in self.target})
        rates = [Edge(e.source, e.target, e.rate*m[e.target]/m[e.source], e.cause)
                 for e in self.K.edges]
        if d > 0:
            rates.extend(Edge(s, self.sink, d, label) for s in self.viable)
        out = self.K.replace(rates, f"common closure rate {d:g}")
        if not np.allclose(out.Q.diagonal(), self.K.Q.diagonal(), rtol=1e-10, atol=1e-13):
            raise ArithmeticError("closure reconstruction changed holding times")
        return out

    def fit_time_scale(self, means: np.ndarray, d: float) -> tuple[np.ndarray, np.ndarray]:
        """Strong comparator. Assume K's entire shape and fit only a time scale.

        Return probabilities and a mask for finite inverses. A boundary estimate
        of zero is returned for scale estimates outside the admissible domain.
        """
        d = positive(d, zero=True)
        means = np.asarray(means, dtype=float)
        if not np.isfinite(means).all() or np.any(means <= 0):
            raise ValueError("sample means must be positive")
        ref_mean = solve(-self.R, np.ones(len(self.R)))[self.i]
        shifted = (means/ref_mean)*d
        valid = shifted < self.alpha
        out = np.zeros_like(shifted)
        a = -self.R - shifted[valid, None, None]*np.eye(len(self.R))
        if a.size:
            b = np.broadcast_to(self.b, a.shape[:-1])
            m = np.linalg.solve(a, b[..., None])[..., 0]
            out[valid] = np.minimum(1., 1./m[:, self.i])
        return out, valid

    def tick_law(self, max_terms: int = 100_000) -> tuple[float, np.ndarray, float]:
        """CDF of the number of uniform Poisson ticks to absorption.

        Stops when the remaining probability is below 1e-15. Draws in the
        unresolved tail trigger an error rather than being silently clipped.
        """
        speed = float(-self.R.diagonal().min())
        sub = np.eye(len(self.R)) + self.R/speed
        a = np.eye(len(self.R))[self.i]
        cdf = []
        for _ in range(max_terms):
            a = a @ sub
            residual = float(a.sum())
            cdf.append(1.-residual)
            if residual < 1e-15:
                return speed, np.maximum.accumulate(cdf), residual
        raise ArithmeticError("increase uniformization mixture terms")

    def times(self, rng: np.random.Generator, size: int | tuple,
              law: tuple[float, np.ndarray, float] | None = None) -> np.ndarray:
        """Draw exact phase-type times up to floating point precision."""
        speed, cdf, _ = law or self.tick_law()
        ticks = np.searchsorted(cdf, rng.random(size), side="right")+1
        if (ticks > len(cdf)).any():
            raise ArithmeticError("draw in unresolved Erlang-mixture tail")
        return rng.gamma(ticks, 1./speed)


@dataclass(frozen=True, slots=True)
class Chronology:
    completion: float
    mean_last: float
    total_variation: float
    kl: float
    gap_cv_limit: float


def equal_rates(n: int, z: float) -> Chronology:
    """Serial rate r, z = rT. Distances to ordered uniform opportunity times.

    Numerical quadrature for the moderate n and z of the experiment. z=0
    means the limiting conditional law, despite zero completion probability.
    """
    if isinstance(n, bool) or not isinstance(n, int) or n < 1:
        raise ValueError("n must be a positive integer")
    z = positive(z, zero=True)
    cv = math.sqrt(n/(n+2))
    if z == 0.:
        return Chronology(0., n/(n+1), 0., 0., cv)

    def g(x):
        return n * x**(n-1)

    def unnormalized(x):
        return g(x) * math.exp(-z*x)

    area = quad(unnormalized, 0., 1., epsabs=0., epsrel=1e-12)[0]
    if not area > 0:
        raise ArithmeticError("unresolved conditional normalizer")
    # expm1 and log1p retain accuracy for rare steps.
    logz = (math.log1p(quad(lambda x: g(x)*math.expm1(-z*x), 0., 1.)[0])
            if z < .1 else math.log(area))
    mean = quad(lambda x: x*unnormalized(x), 0., 1., epsabs=0., epsrel=1e-12)[0]/area
    cut = -logz/z
    tv = quad(lambda x: g(x)*math.expm1(-z*x-logz), 0., cut)[0]
    kl = -z*mean-logz
    success = math.exp(n*math.log(z)+logz-math.lgamma(n+1))
    return Chronology(success, mean, max(0., tv), max(0., kl), cv)


def classification_bound(kl: float, samples: int = 1) -> float:
    """Pinsker upper bound under equal priors and independent histories."""
    if not isinstance(samples, int) or samples <= 0:
        raise ValueError("samples must be a positive integer")
    return .5*(1+min(1., math.sqrt(positive(kl, zero=True)*samples/2)))


def selected_mixture(f: FirstPassage, prior: dict[str, float], deadline: float) -> dict[str, float]:
    """Composition among selected worlds from a *known* initial mixture."""
    if not math.isclose(sum(positive(w, zero=True) for w in prior.values()), 1.):
        raise ValueError("mixture must be normalized")
    joint = {s: w*f.by(deadline, s) for s, w in prior.items()}
    total = sum(joint.values())
    if not total > 0:
        raise ValueError("empty selected population")
    return {s: w/total for s, w in joint.items()}
