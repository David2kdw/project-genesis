"""Small counterexamples and calibrated bounds under success-only sampling."""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.special import gammainc
from scipy.stats import binom

from .chain import Chain, Edge, positive


def detour(eps: float, slow: bool) -> Chain:
    """Build the unconditional network with an external closure rate of 1."""
    if not 0 < eps < 1:
        raise ValueError("eps must be strictly between zero and one")
    # Closed forms avoid subtracting nearly equal rates inside an inverse.
    direct = (1.-eps)/10. if slow else (1.-eps)/(1.+eps)
    detour_rate = (9.+eps)/10. if slow else 2.*eps/(1.+eps)
    return_rate = eps/9. if slow else 1.
    return Chain({"start": [], "hidden": [], "arrived": [], "closed": []},
                 [Edge("start","arrived",direct,"direct"),
                  Edge("start","hidden",detour_rate,"detour"),
                  Edge("hidden","arrived",return_rate,"return"),
                  Edge("start","closed",1.,"window ends"),
                  Edge("hidden","closed",1.,"window ends")], "start")


@dataclass(frozen=True)
class TestPower:
    accuracy: float
    coupling_upper: float
    omitted_probability: float
    risk_lower: float


def best_test(n: int, eps: float) -> TestPower:
    """Optimal equal-prior accuracy for the two specified complete path laws.

    Rounding and the explicitly reported binomial tail are the only numerical
    approximations. Omitted terms count against the risk lower bound.
    """
    if not isinstance(n, int) or n <= 0 or not 0 < eps < 1:
        raise ValueError("n must be positive and 0 < eps < 1")
    hi = min(n, int(binom.ppf(1-1e-13, n, eps)))
    count = np.arange(1, hi+1)
    mass = binom.pmf(count, n, eps)
    omitted = float(binom.sf(hi, n, eps))
    a, b = 2., 1.+eps/9.
    cut = count*math.log(a/b)/(a-b)
    tv = float(mass @ (gammainc(count, a*cut)-gammainc(count, b*cut)))
    overlap = math.exp(n*math.log1p(-eps))
    gap = .5/(1.+eps)-.05
    return TestPower(.5*(1+tv), 1.-.5*overlap, omitted,
                     gap*.5*max(overlap, 1.-tv-omitted))


def empirical_test(n: int, eps: float, rng: np.random.Generator, m: int) -> float:
    """Equal number m of independent datasets per law. Ties count as 0.5."""
    a, b = 2., 1.+eps/9.
    scores = []
    for rate in [a, b]:
        count = rng.binomial(n, eps, m)
        time = rng.gamma(count, 1/rate)
        llr = count*math.log(a/b)-(a-b)*time
        correct = llr > 0 if rate == a else llr < 0
        scores.append((correct + .5*(llr == 0)).mean())
    return float(np.mean(scores))


def count_accuracy(n: int, low: float, high: float) -> float:
    """Equal-prior classification with n independent Bernoulli observations."""
    if not isinstance(n, int) or n <= 0 or not 0. <= low <= high <= 1.:
        raise ValueError("require n>=1 and 0<=low<=high<=1")
    if low == high:
        return .5
    if low == 0.:
        return 1.-.5*(1-high)**n
    if high == 1.:
        return 1.-.5*low**n
    log0 = math.log1p(-low)-math.log1p(-high)
    k = int(n*log0/(log0+math.log(high/low)))
    return float(.5*(1.+binom.cdf(k, n, low)-binom.cdf(k, n, high)))


def confidence_interval(times: np.ndarray, d: float, cap_time: float,
                        tail_limit: float, delta: float = .05):
    """Hoeffding interval for p given P(U > cap_time) <= tail_limit.

    Last axis indexes iid *eventually successful*, uncensored observations.
    Other axes (if any) index datasets. Preselect the cap or correct delta
    for a finite set before choosing adaptively.
    """
    if not 0. <= tail_limit <= 1. or not 0. < delta < 1.:
        raise ValueError("need tail in [0,1] and error probability in (0,1)")
    d = positive(d, zero=True)
    cap_time = positive(cap_time, zero=True)
    tau = np.asarray(times, dtype=float)
    if not tau.ndim or not tau.shape[-1] or not np.isfinite(tau).all() or (tau < 0).any():
        raise ValueError("successful times must be finite, nonnegative and nonempty")
    width = math.expm1(d*cap_time)
    radius = width*math.sqrt(math.log(2./delta)/(2*tau.shape[-1]))
    a = np.exp(d*np.minimum(tau, cap_time)).mean(axis=-1)
    return (1-tail_limit)/(a+radius), 1./np.maximum(1., a-radius)


def boundary_pair(n: int, c: float = .25) -> dict:
    """Lower-bound pair at gamma=d=1 with cap sqrt(n) and a tilted law."""
    if n < 3 or not 0 < c < 1:
        raise ValueError("need n>=3 and 0<c<1")
    b = math.sqrt(n)
    theta = c/math.sqrt(n*math.log(n))
    mean_v = 2.-1./b
    covariance = 2.*math.log(b)-2.+2./b
    variance = 1.+2.*math.log(b)-mean_v**2
    p1 = 1./(2.-theta*covariance)
    upper = .5*math.sqrt(math.expm1(n*math.log1p(theta*theta*variance)))
    return dict(n=n, cap=b, theta=theta, mean_v=mean_v, covariance=covariance,
                variance=variance, p0=.5, p1=p1, tv_upper=upper,
                risk_lower=(p1-.5)*(1-upper)/2)
