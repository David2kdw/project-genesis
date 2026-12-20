"""Timing-only comparison with independent fresh destinations.

Time unit 1000 years. Duration L=16, launches at rate 3/20 over [2,12).
For a whole generation the intensity mass is 3/2. A deterministic delay
is added to each launch. See docs/theory/continuity.md.
"""
from __future__ import annotations

from fractions import Fraction
from math import comb,factorial

UNIT = 10**16


def _uniform_sum(t,j,delay,integrated=False):
    """CDF or integrated CDF of j iid Uniform(2+d,12+d) variables."""
    if j==0:
        return max(t,0) if integrated else int(t>=0)
    x = t-j*(2+delay)
    if x<=0:
        return 0
    if x>=10*j:
        return x-5*j if integrated else 1
    d = j+int(integrated)
    total = sum((-1)**k*comb(j,k)*(x-10*k)**d for k in range(min(j,x//10)+1))
    return total/(factorial(d)*10**j)


def expected(delay,age,average=True):
    """Exact rational count via mean convolutions. Include the founder."""
    d,t = Fraction(delay),Fraction(age)
    if d<0 or t<=0:
        raise ValueError("need nonnegative delay and positive age")
    maxdepth = t//(2+d)
    result = sum(Fraction(3,2)**j*(_uniform_sum(t,j,d,average)
                                    -_uniform_sum(t-16,j,d,average)) for j in range(maxdepth+1))
    return result/(t if average else 1)


def response(mass,resolution,upper):
    """Outward bound in units of UNIT on 1-exp(-3*mass/(20*r*UNIT)).

    For 0<=x<=1.5, alternating Taylor truncations after 18 and 19
    terms bracket 1-exp(-x). Nest as x*(1-x/2*(...)), alternating
    floor and ceiling as remaining products reverse order.
    """
    if not 0<=mass<=10*resolution*UNIT or resolution<=0:
        raise ValueError("invalid probability integral")
    x,y = 3*mass,20*resolution*UNIT
    z = 0
    for j in range(19 if upper else 18,0,-1):
        a,b = x*(UNIT-z),j*y
        z = -((-a)//b) if bool(j%2)==upper else a//b
    return min(UNIT,max(0,z))


def grid(delay,resolution,ages=(100,150,200),kind="active"):
    """Bound the Volterra recursion on whole cells, using directed rounding.

    Output at each age t includes bounds for the point t and for the
    average over founder ages in [0,t). All are integer numerators with
    the listed point or uniform denominator. No interpolation of results.
    """
    d = Fraction(delay)*resolution
    if (d.denominator!=1 or d<0 or type(resolution) is not int or resolution<1
            or not ages or any(type(t) is not int or t<1 for t in ages)
            or kind not in ("active","viable","mean")):
        raise ValueError("integer ages and delay aligned to the mesh required")
    r = resolution
    a,b = 2*r+int(d),12*r+int(d)
    # Prefix integral in units of UNIT/r. Index b is age zero.
    before = UNIT if kind=="viable" else 0
    p = [k*before for k in range(-b,1)]
    q = p.copy()
    targets = {r*t for t in ages}
    result = {}
    for j in range(max(targets)+1):
        if j<16*r and kind!="mean":
            lo,hi = UNIT,UNIT
        else:
            i = j+b-a
            left = min(p[i]-p[j],p[i+1]-p[j+1])
            right = max(q[i]-q[j],q[i+1]-q[j+1])
            if kind=="mean":
                root = UNIT if j<16*r else 0
                lo = root+3*left//(20*r)
                hi = root-((-3*right)//(20*r))
            else:
                lo = response(left,r,False)
                hi = response(right,r,True)
        if not 0<=lo<=hi:
            raise ArithmeticError("invalid envelope")
        if j in targets:
            result[j//r] = dict(point_lo=lo,point_hi=hi,point_den=UNIT,
                                avg_lo=p[-1],avg_hi=q[-1],avg_den=UNIT*j)
        p.append(p[-1]+lo)
        q.append(q[-1]+hi)
    return result
