"""Optimal open-loop encounter duration in the binary Poisson reset bath.

The reference group probability q can differ from 1/2. Only two effective
levels and a common relaxation rate are allowed. See docs/theory/clock.md.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import asin,exp,expm1,isfinite,log,log1p,sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit,logit

from .finite import integer


def _endpoints(p,q,z):
    if not (0<q<p<1 and isfinite(z) and z>=0):
        raise ValueError("require 0 < reference < high probability < 1, finite risk >= 0")


def excess(h,z):
    return expm1(z*h)/z if z else h


def _hazard(h,p,q,z):
    x=expit(logit(q)+h)
    t=exp(z*h)
    return -excess(-h,z)*(p*(1-x)-(1-p)*x*t)


def short(p,q,z=0.):
    """Maximum initial increase of the certainty equivalent and its setting."""
    _endpoints(p,q,z)
    high=(logit(p)-logit(q))/(1+z)
    def derivative(h):
        x=expit(logit(q)+h)
        t=exp(z*h)
        flux=p*(1-x)-(1-p)*x*t
        decay=x*(1-x)*(p+(1-p)*t)+z*(1-p)*x*t
        return flux/t+excess(-h,z)*decay
    h=brentq(derivative,0.,high,xtol=1.e-14)
    return _hazard(h,p,q,z),float(expit(logit(q)+h))


@dataclass(frozen=True)
class Encounter:
    p:float
    q:float
    z:float
    fee:float
    initial:float
    final:float
    duration:float
    work:float

    @property
    def net(self):
        return self.work-self.fee*self.duration

    @property
    def parameter(self):
        if self.duration==0:
            return 0.
        return sqrt((1+self.z)*self.fee/(1-self.z*self.fee))

    def steps(self,n):
        """Midpoint samples on a grid uniform in setting, exact segment times."""
        n=integer(n,"control cells")
        x=np.linspace(self.initial,self.final,n+1)
        centers=.5*(x[:-1]+x[1:])
        if not self.duration:
            return centers,np.zeros(n)
        c,z=self.parameter,self.z
        def cum(y):
            return (2*(1+z-z*c*c)*np.arcsin(np.sqrt(y))/c+
                    (.5+z)*np.log(y*(1-y)))
        dt=-np.diff(cum(x))
        if np.min(dt)<=0:
            raise ArithmeticError("contact intervals below numerical resolution")
        return centers,dt


def optimize(p,q,fee,z=0.):
    """Maximum work certainty equivalent minus a positive contact-time charge."""
    _endpoints(p,q,z)
    if not isfinite(fee) or fee<=0:
        raise ValueError("require positive contact-time rate")
    slope,_=short(p,q,z)
    if fee>=slope:
        return Encounter(p,q,z,fee,q,q,0.,0.)
    c=sqrt((1+z)*fee/(1-z*fee))
    def s(x):
        return sqrt(x*(1-x))
    def h(x):
        return logit(x)-logit(q)
    def y(x):
        return x+c*s(x)
    def diff(x):
        return expit(logit(p)-z*h(x))-y(x)
    start=brentq(diff,q,p,xtol=8.e-15)
    def rate(x):
        v=excess(h(x),z)
        return c*s(x)*v/(1+z*y(x)*v)
    if rate(start)<=fee:
        # V and duration vanish at threshold. Allow only roundoff here.
        if slope-fee<2.e-13:
            return Encounter(p,q,z,fee,q,q,0.,0.)
        raise ArithmeticError("positive time optimum not bracketed")
    end=brentq(lambda x:rate(x)-fee,q,start,xtol=8.e-15)
    step=asin(sqrt(start))-asin(sqrt(end))
    time=2*(1+z-z*c*c)/c*step+(.5+z)*log(start*(1-start)/(end*(1-end)))
    def scale(x):
        return log1p(y(x)*expm1(z*h(x)))/z if z else y(x)*h(x)
    work=scale(start)-scale(end)+log((1-start)/(1-end))-2*c*step
    if not 0<time or work-fee*time< -5.e-12:
        raise ArithmeticError("invalid integrated clock solution")
    return Encounter(p,q,z,fee,float(start),float(end),float(time),float(work))


def exponent(p,q,base,fee):
    if not isfinite(base) or base<=0:
        raise ValueError("require a positive per-input cost")
    def margin(z):
        return optimize(p,q,fee,z).net-base
    if margin(0.)<=0:
        return 0.
    high=1.
    while margin(high)>0:
        high*=2
        if high>1.e9:
            raise ArithmeticError("exponent too large for numerical search")
    return brentq(margin,0.,high,xtol=1.e-13)


def isolated(p,q,fee,z=0.):
    """Best single setting and duration, from the probability of a reset."""
    slope,x=short(p,q,z)
    if fee<=0 or not isfinite(fee):
        raise ValueError("require a positive contact-time charge")
    if fee>=slope:
        return 0.,q,0.
    # Gain = -ln[1-z*slope*(1-exp(-t))]/z. Marginal gain equals fee.
    ratio=fee*(1-z*slope)/(slope*(1-z*fee))
    time=-log(ratio)
    work=-log1p(-z*slope*(1-ratio))/z if z else slope*(1-ratio)
    return work-fee*time,x,time
