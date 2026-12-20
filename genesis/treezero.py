"""Exact recurrences for a null on a growing coverage tree.

Binomial offspring can be read as independent bonds in a rooted tree.
The origin is the receiver, and is never among its own potential donors.
"""
from __future__ import annotations

from decimal import Decimal
from math import log
from .finite import integer
from .routes import probability


def tree_null(b,p,f,depth):
    """Direct recurrence, intended for moderate depth (round-off at tiny f)."""
    integer(b,"branching",2)
    integer(depth,"depth",0)
    probability(p)
    probability(f)
    s = 1
    for _ in range(depth):
        s = (1-p+p*(1-f)*s)**b
    return s


def thresholds(b,alpha=.05):
    integer(b,"branching",2)
    if not 0.<alpha<1.:
        raise ValueError("alpha must be strictly between 0 and 1")
    t = alpha**(1./b)
    p0 = 1.-t
    star = p0/(1.-alpha)
    a,d = log(b*star),-log(b*star*t**(b-1))
    return dict(growth=1./b,floor=p0,star=star,A=a,B=d,rate=a*d/(a+d))


def limiting_upper(b,p,alpha=.05):
    """The n -> infinity endpoint with fixed p in the binomial tree."""
    probability(p)
    params = thresholds(b,alpha)
    if p<=params["floor"]:
        return 1.
    if p>=params["star"]:
        return 0.
    return (params["floor"]-p*(1.-alpha))/(p*alpha)


def fixed_point_null_bound(b,p,f,depth,unit,up):
    """Integer arithmetic, with p and f encoded as integers over unit.

    Return an outer bound on unit * P0. All products of nonnegative
    quantities are monotone. up=True uses ceilings, up=False floors.
    """
    for name,x,low in (("b",b,2),("depth",depth,0),("unit",unit,1),
                       ("p",p,0),("f",f,0)):
        if type(x) is not int or x<low:
            raise ValueError(f"invalid integer {name}")
    if p>unit or f>unit:
        raise ValueError("integer probability exceeds denominator")
    def divide(x,y):
        return -((-x)//y) if up else x//y
    u2,den = unit*unit,unit**(b-1)
    d = p*(unit-f)
    c = unit-p
    s = unit
    for _ in range(depth):
        base = c+divide(d*s,u2)
        nxt = divide(base**b,den)
        if nxt==s:
            break
        s = nxt
    return s


def decimal_search(b,depth,p,alpha,digits=14):
    """Propose decimal endpoints. Final checks should use integer bounds.

    Decimal precision is controlled by the caller. Narrow the order of
    magnitude first, then bisect on a grid with relative spacing <=10^-digits.
    """
    if not Decimal(0)<alpha<1 or not Decimal(0)<=p<=1:
        raise ValueError("probability out of range")
    one = Decimal(1)
    c = one-p

    def accept(f):
        d = p*(one-f)
        s = one
        for _ in range(depth):
            x = (c+d*s)**b
            if x==s:
                break
            s = x
        return s>=alpha
    if accept(one):
        return "1","1"
    i,j = 0,1
    while not accept(one.scaleb(-j)):
        i,j = j,j*2
    while j-i>1:
        k = (i+j)//2
        if accept(one.scaleb(-k)):
            j = k
        else:
            i = k
    scale = j+digits
    lo,hi = 10**digits,10**(digits+1)
    while hi-lo>1:
        k = (lo+hi)//2
        if accept(Decimal(k).scaleb(-scale)):
            lo = k
        else:
            hi = k
    return str(Decimal(lo-1).scaleb(-scale)),str(min(Decimal(hi+1).scaleb(-scale),one))
