"""Energy from temporal differences, stored in a capped reserve with a load.

Symbols are exchangeable coordinates on a finite cyclic group. Work and
balances are in k_B T. The capped reserve starts at H and fails strictly
below zero after the current load. Every work setting is selected before
the current symbol. See docs/theory/reserve.md for the physical boundary.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import fsum, isfinite

import numpy as np
from scipy.optimize import brentq
from scipy.special import logsumexp


def distribution(probabilities, *, full=True):
    p = np.asarray(probabilities,dtype=float)
    if (p.ndim!=1 or len(p)<2 or not np.isfinite(p).all() or
            (p<0).any() or (full and (p==0).any()) or abs(fsum(p)-1.)>1.e-12):
        raise ValueError("expected a normalized law with valid probabilities")
    return p/fsum(p)


def innovations(increment,disturbance):
    """P(Y=i) for Y = (X_new - X_old) - memory disturbance modulo d."""
    p,q = (distribution(v,full=False) for v in (increment,disturbance))
    if len(p)!=len(q):
        raise ValueError("increment and marker alphabets differ")
    return np.array([np.roll(p,-i)@q for i in range(len(q))])


def quench(setting):
    q = distribution(setting)
    return np.log(q*len(q))


def divergence(p,q):
    p,q = distribution(p),distribution(q)
    if p.shape!=q.shape:
        raise ValueError("distributions on different alphabets")
    return max(0.,fsum(p*(np.log(p)-np.log(q))))


def certainty(values,p,z):
    """-log E exp(-z X)/z, continuous at z=0."""
    v = np.asarray(values,dtype=float)
    mu = fsum(p*v)
    if z==0:
        return mu
    x = -z*(v-mu)
    if np.max(abs(x))<.25:
        return mu-np.log1p(fsum(p*np.expm1(x)))/z
    return mu-logsumexp(x,b=p)/z


def renyi(source,alpha):
    p = distribution(source)
    if not 0<=alpha<=1:
        raise ValueError("expected order in [0,1]")
    if alpha==0:
        return 0.
    if alpha<.5:
        return float(np.log1p(np.expm1(alpha*quench(p)).mean())/(alpha-1))
    return float(certainty(quench(p),p,1-alpha))


def tilt(source,alpha):
    p = distribution(source)
    if not 0<=alpha<=1:
        raise ValueError("expected interpolation in [0,1]")
    a = np.power(p,alpha)
    return a/a.sum()


def ideal(source,load):
    """Achievable optimal duration exponent and setting, with no finite-horizon claim."""
    p = distribution(source)
    if not np.isfinite(load) or load<=0:
        raise ValueError("positive net load required")
    if load>=renyi(p,1.):
        return 0.,p
    a = brentq(lambda v:renyi(p,v)-load,0.,1.,xtol=1.e-15)
    if a<=0:
        raise ArithmeticError("optimal order below numerical resolution")
    return (1-a)/a,tilt(p,a)


def positive_root(f,mean):
    """f is a negative-exponential certainty equivalent of net work, f(0)=mean."""
    if mean<=0:
        return 0.
    end = 1.
    while f(end)>0:
        end *= 2
        if end>2.**46:
            raise ArithmeticError("no resolved positive crossing")
    return brentq(f,0.,end,xtol=1.e-14)


@dataclass(frozen=True)
class Cycle:
    """A fixed protocol. Each return starts at equilibrium.

    Empty path means the ideal return and requires a separate first setting.
    For a finite path use Cycle.finite with the initial setting and every
    intermediate equilibrium. Degeneracy at the two endpoints is implicit.
    """
    source: np.ndarray
    setting: np.ndarray
    load: float
    returns: tuple=()

    def __post_init__(self):
        p = distribution(self.source)
        q = distribution(self.setting)
        if len(p)!=len(q) or not isfinite(self.load) or self.load<=0:
            raise ValueError("inconsistent cycle dimensions or load")
        path = tuple(distribution(v) for v in self.returns)
        if any(v.shape!=p.shape for v in path):
            raise ValueError("inconsistent return path")
        if path and np.ptp(path[-1])!=0:
            raise ValueError("finite return path must end at uniform levels")
        for x in (p,q,*path):
            x.setflags(write=False)
        object.__setattr__(self,"source",p)
        object.__setattr__(self,"setting",q)
        object.__setattr__(self,"returns",path)

    @classmethod
    def finite(cls,source,levels,load):
        path = np.asarray(levels,dtype=float)
        if path.ndim!=2 or min(path.shape)<1:
            raise ValueError("supply at least the first equilibrium setting")
        u = np.full(path.shape[1],1/path.shape[1])
        return cls(source,path[0],load,tuple(path[1:])+(u,))

    def contributions(self):
        """Pairs of probabilities and work gains for independent quenches."""
        yield self.source,quench(self.setting)
        q = self.setting
        for v in self.returns:
            yield q,np.log(v)-np.log(q)
            q = v

    def value(self,z=0.):
        if not np.isfinite(z) or z<0:
            raise ValueError("require finite nonnegative risk parameter")
        return fsum(certainty(w,p,z) for p,w in self.contributions())-self.load

    @property
    def exponent(self):
        return positive_root(self.value,self.value())

    @property
    def variance(self):
        return fsum(p@((w-p@w)**2) for p,w in self.contributions())

    @property
    def cushion(self):
        """Sufficient for all finite quench losses plus one cycle's load."""
        return self.load + fsum(-min(w.min(),0.) for _,w in self.contributions())

    def sample(self,rng,size):
        if not isinstance(size,int) or isinstance(size,bool) or size<=0:
            raise ValueError("positive integer sample count required")
        out = np.zeros(size)
        for p,w in self.contributions():
            out += w[rng.choice(len(p),size=size,p=p)]
        return out-self.load
