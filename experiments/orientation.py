"""D2e. Limiting two-epoch minimax risks by two positive Laplace mixtures."""
from __future__ import annotations

from functools import lru_cache
from math import exp,log,pi,sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre

from .common import table
from .epoch_paths import OUT
from .tag_budget import limits

C = 2*log(2)
S = (.0001,.001,.01,.05,.125,.25,.5,1.,2.,5.,10.)
B = (.01,.1,.5,1.,2.,4.,8.,16.,32.,64.,128.)


@lru_cache(None)
def rule(order, start, stop):
    """Composite Gauss-Legendre nodes on [0,2^stop], with dyadic panels."""
    x,w = roots_legendre(order)
    right = np.exp2(np.arange(start,stop+1))
    left = np.r_[0.,right[:-1]]
    half = (right-left)/2
    t = half[:,None]*(1+x)+left[:,None]
    return t.ravel(),(half[:,None]*w).ravel()


@lru_cache(None)
def spectrum(order):
    t,w = rule(order,-8,5)
    a = w/np.cosh(.5*pi*t)
    lam = (1+t*t)/2
    if abs(a.sum()-1)>1.e-13 or abs(a@lam-1)>1.e-13:
        raise ArithmeticError("hyperbolic-secant mixing law")
    return lam,a


def mmse(x,order=24):
    lam,w = spectrum(order)
    return np.exp(-np.asarray(x)[...,None]*lam) @ w


class Difference:
    """Risks for many values of s at a fixed b.

    Subtract the limit obtained when the two levels can be distinguished
    perfectly up to temporal ordering. Integrate only the nonnegative
    corrections in units of the separation divided by twice the noise SD.
    """
    def __init__(self,b,order=24):
        if b<=0:
            raise ValueError("positive budget required")
        y,v = rule(order,-9,4)
        lam,w = spectrum(order)
        t = -np.outer(y*y,lam)
        old = np.exp(t)
        missing = -np.expm1(t)
        z = C*b*lam
        exact = np.exp(-b*missing)*(-np.expm1(-b*old))
        noisy = np.exp(-np.outer(missing@w,z))*(-np.expm1(-np.outer(old@w,z)))
        # Integrating the two nonnegative excesses avoids cancellation.
        self.floor = np.array([.5*(np.exp(-z)@w),.5*exp(-b)])
        self.square = y*y
        self.excess = (2/sqrt(pi)*v*self.square)[:,None]*np.stack((noisy@w,exact@w),axis=1)

    def risks(self,s):
        if s<0 or s>1.e5:
            raise ValueError("quadrature not configured for this variance")
        if s==0:
            return self.floor
        return self.floor+s**1.5*(np.exp(-s*self.square)@self.excess)

    def value(self,s):
        x,y = self.risks(s)
        return y-x

    def boundary(self):
        if self.value(0.)>=0:
            return None
        start = -4.
        while self.value(exp(start))>0:
            start *= 2
            if start < -704:
                raise ArithmeticError("boundary too small")
        end = 1.
        while self.value(exp(end))<0:
            end += 1
        return exp(brentq(lambda p:self.value(exp(p)),start,end,xtol=1.e-14))


def constants(order=32):
    lam,w = spectrum(order)
    return .5*(w@lam**(-1.5))


def limiting():
    for b in B:
        primary = Difference(b)
        other = Difference(b,36)
        for s in S:
            n,e = primary.risks(s)
            x,y = other.risks(s)
            l,m = limits(s,b)
            check = max(abs(x-n)/x,abs(y-e)/y)
            if check>1.e-10 or n>l+1.e-10 or e>m+1.e-10:
                raise ArithmeticError((b,s,n,e,l,m,check))
            yield dict(total_bits=b,noise=s,noisy=x,erased=y,diff=y-x,lin_noisy=l,
                       lin_erased=m,rev=int((l-m)*(x-y)<0),relative_check=check)


def thresholds():
    for b in B:
        r = Difference(b,36)
        var = r.boundary()
        check = Difference(b,24).boundary()
        yield dict(total_bits=b,perfect_noisy=r.floor[0],perfect_erased=r.floor[1],
                   threshold=var or "",relative_check=abs(check/var-1) if var else "",
                   left=r.value(var*.99) if var else "",right=r.value(var*1.01) if var else "")


def tails():
    k = constants(32)
    for b in (16.,64.,256.,1024.,4096.,16384.):
        r = Difference(b,36)
        for s in (.0001,.01,.125,1.,10.):
            n,e = r.risks(s)
            yield dict(total_bits=b,noise=s,noisy=n,erased=e,ratio=n/e,
                       noisy_scaled=n*(C*b/s)**1.5,erased_scaled=e*(b/s)**1.5,
                       ratio_limit=C**-1.5,scaled_limit=k)


if __name__=="__main__":
    table(OUT/"limits.csv",limiting())
    table(OUT/"thresholds.csv",thresholds())
    table(OUT/"tail.csv",tails())
    print("crossover when s tends to zero",brentq(lambda b:float(Difference(b).value(0.)),.05,16.))
    print("scaled constant",constants(),"ratio",C**-1.5)
