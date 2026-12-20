"""D2a. Exact conditional variances for a two-route, five-site example.

The long route is 0,3,2,1. The short one is 0,4,1. Ages are supplied
in that order along each route. This includes no Laplacian operations.
"""
from __future__ import annotations

from fractions import Fraction as F
from itertools import product

from .ages import OUT
from .common import table


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def jumps(order,age):
    x = [0]*5
    for i,j,t in zip(order[:-1],order[1:],age,strict=True):
        x[i] -= t
        x[j] += t
    return x


def parabola(mask, noise):
    # A x² - 2 B x + C, x is the weight of the longer route.
    a = jumps((0,3,2,1),mask[:3])
    b = jumps((0,4,1),mask[3:])
    u,v,w = dot(a,a),dot(b,b),dot(a,b)
    return u+v-2*w+5*noise, v-w+2*noise, v+2*noise


def exact(s=F(1,8)):
    x0 = F(2,5)
    for mask in product((0,1),repeat=5):
        a,b,c = parabola(mask,s)
        x = b/a
        known = c-b*x
        fixed = a*x0*x0-2*b*x0+c
        if x < 0 or x>1 or known>fixed or known<=0:
            raise ArithmeticError("invalid quadratic optimum")
        yield dict(old="".join(map(str,mask)), long_weight=x, fixed=fixed,
                   known=known, gain=fixed-known)


def diff(noise):
    return sum(r["known"] for r in exact(noise))/32 - (1+F(6,5)*noise)


if __name__=="__main__":
    rows = list(exact())
    table(OUT/"pentagon.csv",rows)
    for column in ("fixed","known","gain"):
        print(column,sum(r[column] for r in rows)/32)
    low,high = F(1,8),F(1)
    assert diff(low)<0<diff(high)
    while high-low > F(1,10**14):
        mid = (low+high)/2
        if diff(mid)>0:
            high = mid
        else:
            low = mid
    print("noise root", low, high, float(low),float(high))
