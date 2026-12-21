"""Exact reciprocal-tail optimum for the I4f raw second-hit estimator only.

Independent of floating-point search. See docs/theory/visit-optimization.md.
"""
from __future__ import annotations

from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt


@lru_cache(maxsize=4096)
def _chunk(i,k):
    """H_{(i+1)2^k} - H_{i2^k}, by binary splitting."""
    if k==0:
        return Q(1,i+1)
    return _chunk(i*2,k-1)+_chunk(i*2+1,k-1)


@lru_cache(maxsize=1024)
def harmonic(n):
    if type(n)!=int or n<0:
        raise ValueError("nonnegative integer required")
    return sum((_chunk((n>>k)-1,k) for k in range(n.bit_length()) if (n>>k)&1),Q(0))


def endpoints(budget,m):
    """Raw risks at eligibility one, (uniform, truncated periodic hull)."""
    if type(budget)!=int or type(m)!=int or not 1<=m<=budget:
        raise ValueError("need integer budget at least cap at least one")
    if m==1:
        x = Q(budget+1,4*budget)
        return x,x
    n = budget//2
    j,u = divmod(m,2)
    a = 2*harmonic(m)-4+Q(5,m+1)+Q(n-1,(m+1)**2)
    b = 2*harmonic(j)-1+Q(u,j+1)
    return a/n,b/n


def optimum(budget):
    """Return optimal (risk, cap) for uniform alone and all stationary laws.

    Use of floor(B/2) fresh fields at M>=2 is part of the definition here.
    """
    one = endpoints(budget,1)[0],1
    if budget<2:
        return one,one
    n = budget//2
    def rising(m):
        return (2*m-1)*(m+1)*(m+2)>=(n-1)*(2*m+3)
    hi = max(2,isqrt(n))
    while hi<budget and not rising(hi):
        hi+=1
    while hi>2 and rising(hi-1):
        hi-=1
    u = min(one,(endpoints(budget,hi)[0],hi))
    lo = 2
    # First m with bounded-gap risk >= uniform on the falling branch,
    # or the last term of that branch if the curves never cross there.
    while lo<hi:
        mid = (lo+hi)//2
        a,b = endpoints(budget,mid)
        if a<=b:
            hi = mid
        else:
            lo = mid+1
    s = min([one]+[(max(endpoints(budget,v)),v) for v in (lo-1,lo) if v>=2])
    return u,s


def mixture_bounds(budget):
    """Return (lower, upper, feasible cap) for all unknown iid mixtures."""
    (lo,_),(hi,cap) = optimum(budget)
    s = isqrt(budget//2)
    if s>=2:
        hi,cap = min((hi,cap),(endpoints(budget,s)[0],s))
    if hi<lo:
        raise ArithmeticError("invalid class ordering")
    return lo,hi,cap
