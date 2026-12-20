"""Zero-arrival laws. The origin rate f is a probability per candidate.

An exposure is the event that a marked origin would be detected. Its
probability is fixed between the shared and private map experiments.
"""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
import math

import numpy as np


def probability(x):
    x = float(x)
    if not 0. <= x <= 1.:
        raise ValueError("probabilities must be finite numbers in [0,1]")
    return x


def power(f, k):
    """(1-f)^k, with exponent 0 interpreted as an empty product."""
    if k == 0:
        return 1.
    return 0. if f == 1. else math.exp(k*math.log1p(-f))


def upper(null: Callable[[float],float], alpha: float=.05) -> float:
    """Supremum f such that P(0 | f) >= alpha, for a nonincreasing null."""
    if not 0. < alpha < 1.:
        raise ValueError("alpha must be strictly between zero and one")
    left,right = 0.,1.
    if probability(null(right)) >= alpha:
        return right
    for _ in range(64):
        mid = (left+right)*.5
        if probability(null(mid)) >= alpha:
            left = mid
        else:
            right = mid
    return right


@dataclass(frozen=True)
class Exposure:
    """A discrete distribution on exposed counts 0,...,V."""
    probabilities: np.ndarray

    def __post_init__(self):
        p = np.array(self.probabilities,dtype=float,copy=True)
        if (p.ndim!=1 or p.size==0 or not np.all(p>=0)
                or abs(p.sum()-1)>1e-11):
            raise ValueError("expected a probability distribution")
        p /= p.sum()
        p.flags.writeable = False
        object.__setattr__(self,"probabilities",p)

    @property
    def cap(self):
        return len(self.probabilities)-1

    @property
    def mean(self):
        return float(self.probabilities @ np.arange(self.cap+1))

    def null(self, f):
        f = probability(f)
        if not f:
            return 1.
        if f == 1. or not self.cap:
            return float(self.probabilities[0])
        k, = np.nonzero(self.probabilities)
        return min(1.,float(self.probabilities[k] @ np.exp(k*math.log1p(-f))))

    def gate(self, g):
        """One independent receiver test shared by all potential arrivals."""
        p = probability(g)*self.probabilities
        p[0] += 1.-g
        return Exposure(p)


def private_null(f, marginals):
    """Each origin independently gets through with its own probability."""
    p = np.asarray(marginals,dtype=float)
    if p.ndim!=1 or not np.all((0 <= p) & (p <= 1)):
        raise ValueError("expected a vector of probabilities")
    x = probability(f)*p
    if np.any(x==1.):
        return 0.
    return math.exp(float(np.log1p(-x).sum()))


@dataclass(frozen=True)
class Moments:
    """Sharp bounds given P(K=0), E(K), 0 <= K <= cap. No topology."""
    cap: int
    mean: float
    atom: float

    def __post_init__(self):
        b = 1.-probability(self.atom)
        v = self.cap
        if (not isinstance(v,(int,np.integer)) or v<0 or
                not b-1e-12 <= self.mean <= b*v+1e-11 or
                (v==0 and b) or (b==0 and self.mean!=0)):
            raise ValueError("unattainable moments")
        object.__setattr__(self,"mean",min(b*v,max(b,self.mean)))

    def shared(self,f):
        f = probability(f)
        a,v = self.atom,self.cap
        if a==1.:
            return (1.,1.)
        if v==1:
            return (1.-f*(1-a),)*2
        x = min(v, max(1., self.mean/(1-a)))
        k = math.floor(x)
        # Integer Jensen lower interpolation and endpoint chord.
        low = power(f,k)*(1.-f*(x-k))
        w = (x-1.)/(v-1.)
        high = (1-w)*(1-f)+w*power(f,v)
        return min(1.,a+(1-a)*low),min(1.,a+(1-a)*high)

    def private(self,f):
        f = probability(f)
        b,v = 1.-self.atom,self.cap
        if not b:
            return (1.,1.)
        x = min(v, max(1., self.mean/b))
        k = math.floor(x)
        # Given K>0, pack the marginals into the fewest possible sites
        # for the minimum. A random relabeling gives the maximum.
        return (power(f*b,k)*(1.-f*b*(x-k)),
                power(f*min(b,self.mean/v),v))


@dataclass(frozen=True)
class Envelope:
    """The first law puts *more* mass toward small exposures."""
    small: Exposure
    empirical: Exposure | None
    large: Exposure
    epsilon: float


def conditional_band(histogram,atom,gamma=.01,deterministic=False):
    """DKW band conditional on K>0, with known atom and fixed support.

    Supply the per-setting tail budget gamma. Use deterministic=True only
    when the exact count is known (not when it happened to be constant).
    """
    counts = np.asarray(histogram)
    if (counts.ndim!=1 or counts.size==0 or counts.dtype.kind not in 'iu'
            or np.any(counts<0) or not 0.<gamma<1.):
        raise ValueError("invalid histogram or tail probability")
    a = probability(atom)
    n = int(counts[1:].sum())
    if ((counts.size==1 and a!=1) or (n and a==1) or (counts[0] and not a)):
        raise ValueError("incompatible support")
    if a==1.:
        e = Exposure(np.r_[1.,np.zeros(len(counts)-1)])
        return Envelope(e,e,e,0.)
    if deterministic and (a!=0. or np.count_nonzero(counts)!=1):
        raise ValueError("expected a point mass with positive count")
    eps = 0. if deterministic else min(1., math.sqrt(math.log(2/gamma)/(2*n))) if n else 1.
    cdf = counts[1:-1].cumsum()/max(n,1)
    def law(offset):
        c = np.r_[0.,np.clip(cdf+offset,0.,1.),1.]
        return Exposure(np.r_[a,(1.-a)*np.diff(c)])
    return Envelope(law(eps),law(0.) if n else None,law(-eps),eps)
