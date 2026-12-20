"""Integer enclosures of centered normal success and failure probabilities.

Not a general probability library. Designed for signs well above 1e-86.
Integrate exp(-t²/2) by an outward Taylor sum and a tail cut at 20.
"""
from __future__ import annotations

from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

S = 10**230
TERMS = 1150
CUT = 20


def up(n: int,d: int) -> int:
    return -((-n)//d)


@lru_cache(maxsize=4096)
def integral(q: F):
    """Return integer bounds, scale S, for the integral from 0 to sqrt(q)."""
    q = F(q)
    if q < 0:
        raise ValueError("negative argument")
    if q > CUT**2:
        return full()
    if q == 0:
        return 0,0
    a,b = q.numerator, 2*q.denominator
    x = isqrt((S*S*q.numerator)//q.denominator)
    low = high = lo = hi = S
    for j in range(1,TERMS+1):
        lo,hi = lo*a//(b*j),up(hi*a,b*j)
        d = 2*j+1
        if j%2:
            low -= up(hi,d)
            high -= lo//d
        else:
            low += lo//d
            high += up(hi,d)
    # Taylor remainder of exp(-x), x>=0, is bounded by the first omitted term.
    err = up(hi*a,b*(TERMS+1)*(2*TERMS+3))
    if low-err < 0:
        raise ArithmeticError("increase precision")
    return (low-err)*x//S, up((high+err)*(x+1),S)


@lru_cache(None)
def full():
    """Bound the integral to infinity by adding < exp(-200)/20 < 10^-86."""
    a,b = integral(F(CUT**2))
    assert 20*27**200>10**286
    return a,b+S//10**86


@lru_cache(maxsize=4096)
def success(width, var):
    if width < 0 or var < 0:
        raise ValueError("negative width or variance")
    if var == 0:
        return S,S
    a,b = integral(F(width)**2/F(var))
    c,d = full()
    return a*S//d,min(S,up(b*S,c))


def failure(width, dist):
    """Bounds on failure for a probability mass function over variances."""
    if sum(dist.values()) != 1 or min(dist.values()) < 0:
        raise ValueError("invalid distribution")
    a = b = 0
    for v,p in dist.items():
        h,k = success(width,v)
        a += F(p)*(S-k)
        b += F(p)*(S-h)
    return a.__floor__(),b.__ceil__()


def compare(width, shared, dispersed):
    """Bounds on dispersed minus shared success, together with shared failure."""
    a,b = failure(width,shared)
    c,d = failure(width,dispersed)
    return dict(lo=a-d, hi=b-c, miss_lo=a, miss_hi=b)
