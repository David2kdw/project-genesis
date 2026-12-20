"""I3b. Floor sensitivity of six exact fitted laws and noisy histograms."""
from __future__ import annotations

import numpy as np
from functools import lru_cache
from scipy.optimize import brentq
from scipy.stats import beta, binom

from .common import table
from .field_bounds import records
from .field_fit import OUT, read_data
from .field_moments import endpoints, hankel, last_pivot, moments, weighted
from .provision_proof import Box, SCALE, ceil, num

FLOORS = ("0",".0001",".001",".01",".05",".10",".15",".20",".30",".50",".75")
DIGITS = 10**24


def cap(seq):
    m = len(seq)-1
    r, odd = divmod(m,2)
    h = weighted(seq,1,odd)

    def positive(z):
        A = hankel([b-z*a for a,b in zip(h,h[1:])],r)
        k = last_pivot(A)
        if k.lo <= 0 <= k.hi:
            raise ArithmeticError("boundary uncertainty")
        return k.lo>0
    lo,hi = 0,DIGITS
    if not positive(num(0)) or positive(num(1)):
        raise ArithmeticError("no interior support bound")
    while hi-lo>1:
        j=(lo+hi)//2
        if positive(num(j)/DIGITS):
            lo=j
        else:
            hi=j
    return Box(lo*SCALE//DIGITS,ceil(hi*SCALE,DIGITS))


def mass_upper(seq,e):
    m = len(seq)-1
    r, odd = divmod(m,2)
    if e.lo == e.hi == 0:
        return num(1)
    if e.lo <= 0 or e.hi >= SCALE:
        raise ValueError("interior floor required")
    h = weighted(seq,0,1-odd)
    A = hankel([b-e*a for a,b in zip(h,h[1:])], r+odd)
    pivot = last_pivot([row[::-1] for row in A[::-1]])
    z = 1+pivot/e
    if z.lo <= 0:
        raise ArithmeticError("check floor feasibility first")
    return Box(min(SCALE,z.lo),min(SCALE,z.hi))


def binomial(y,n,alpha,upper):
    if upper:
        return 1. if y==n else beta.ppf(1-alpha,y+1,n-y)
    return 0. if y==0 else beta.ppf(alpha,y,n-y+1)


def sampling_bounds(y,alpha=.05/36):
    # Five one-sided binomial limits and one conditional test per series.
    n,k = int(sum(y)),int(sum(y[1:]))
    p_lo,p_hi = (binomial(k,n,alpha,flag) for flag in (False,True))
    one_lo,one_hi = (binomial(int(y[1]),k,alpha,flag) for flag in (False,True))
    two_hi = binomial(int(y[2]),k,alpha,True)
    return p_lo,p_hi,one_lo,one_hi,two_hi


@lru_cache(None)
def floor_ceiling(m, positives, total, alpha=.05/36):
    """Invert a conditional test based on total successes among positive sites."""
    if positives == 0 or total == positives*m:
        return 1.
    if not 0 < positives <= total < m*positives:
        raise ValueError("inconsistent counts")
    def tail(e):
        if e == 0.:
            return 1.-alpha
        h = binom.pmf(np.arange(1,m+1), m, e)
        h /= h.sum()
        p = np.ones(1)
        for _ in range(positives):
            p = np.convolve(p,h)[:total-positives+1]
        return p.sum()-alpha
    return brentq(tail,0.,1.,xtol=2e-14)


def finite(y,e):
    m = len(y)-1
    l,h,l1,h1,h2 = sampling_bounds(y)
    lower = l*(1.+(m-1)/(2*m)*l1**2/h2)
    basic = 1. if e==0 else min(1.,h/(1.-(1.-e)**m))
    single = 1. if e==0 else min(1.,h*(1.+(1.-e)/(m*e)*h1))
    ceiling = floor_ceiling(m,int(sum(y[1:])),int(y@np.arange(m+1)))
    return dict(floor_upper=ceiling, positive_lower=l, positive_upper=h, singleton_lower=l1,
                singleton_upper=h1, doubleton_upper=h2, lower=lower,
                upper_any=basic, upper_single=single, upper=min(basic,single),
                empty=int(e>ceiling or lower>min(basic,single)))


def emit():
    hist = read_data()
    for r in records("candidates.csv"):
        name = r["name"]
        seq = moments(r)
        lb, threshold = endpoints(seq)
        maximum = cap(seq)
        for e in FLOORS:
            z = num(e)
            if z.hi < maximum.lo:
                ub = mass_upper(seq,z)
                if ub.hi < lb.lo:
                    raise ArithmeticError("inconsistent range")
                if (ub.hi == SCALE) != (z.hi<threshold.lo):
                    raise ArithmeticError("all-positive threshold")
            elif z.lo > maximum.hi:
                ub = None
            else:
                raise ArithmeticError("uncertain floor")
            row = dict(name=name,e=e,denominator=DIGITS)
            for label, bound in (("cap",maximum),("min",lb),("max",ub)):
                if bound is not None and bound.hi-bound.lo > SCALE//10**21:
                    raise ArithmeticError("precision")
                row[label+"_lo"] = "" if bound is None else bound.lo*DIGITS//SCALE
                row[label+"_hi"] = "" if bound is None else ceil(bound.hi*DIGITS,SCALE)
            row["compatible"] = int(ub is not None)
            yield row,dict(name=name, e=e, **finite(hist[name],float(e)))


if __name__ == "__main__":
    exact,sample = zip(*emit())
    table(OUT/"floors.csv",exact)
    table(OUT/"confidence.csv",sample)
