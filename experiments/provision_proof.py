"""Outward integer intervals for four H3 constructions and one common bound.

Scale is fixed, all input numbers are rational and all endpoints retained as
integers. An alternating series encloses 1-exp(-z) for 0 <= z <= 2.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

from .common import table

SCALE = 10**170
OUT = Path("results/provision")


def ceil(a,b):
    return -((-a)//b)


@dataclass(frozen=True,slots=True)
class Box:
    lo: int
    hi: int

    def __post_init__(self):
        if type(self.lo) is not int or type(self.hi) is not int or self.hi<self.lo:
            raise ArithmeticError("interval endpoints")

    def __add__(self,other):
        z = num(other)
        return Box(self.lo+z.lo,self.hi+z.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi,-self.lo)

    def __sub__(self,other):
        return self+-num(other)

    def __rsub__(self,other):
        return -self+num(other)

    def __mul__(self,other):
        b = num(other)
        xs = (self.lo*b.lo,self.hi*b.lo,self.lo*b.hi,self.hi*b.hi)
        return Box(min(xs)//SCALE,ceil(max(xs),SCALE))

    __rmul__ = __mul__

    def __truediv__(self,other):
        z = num(other)
        if z.lo<=0:
            raise ArithmeticError("only divide by positive intervals")
        return self*Box(SCALE**2//z.hi,ceil(SCALE**2,z.lo))

    def abs_upper(self):
        x = max(abs(self.lo),abs(self.hi))
        return Box(x,x)


def num(v):
    if isinstance(v,Box):
        return v
    if type(v) not in (str,int,Fraction):
        raise TypeError("exact input required")
    x = Fraction(v)*SCALE
    return Box(x.numerator//x.denominator,ceil(x.numerator,x.denominator))


a,b = num(".9659925"),num(".8018505")


def point(x):
    if not 0<=x<=2*SCALE:
        raise ValueError("coverage domain")
    lo,hi = 0,0
    bot,top = SCALE,SCALE
    # Terms z^j/j!. The partial sum at 180 is below coverage,
    # the next odd sum above. Consecutive terms decrease for j>=1.
    for j in range(1,182):
        bot,top = bot*x//(j*SCALE),ceil(top*x,j*SCALE)
        if j%2:
            if j<181:
                lo += bot
            hi += top
        else:
            lo -= top
            hi -= bot
    return Box(lo,hi)


def cover(z):
    return Box(point(z.lo).lo,point(z.hi).hi)


def pair(x,y,u,v,B):
    """Two groups, possibly representing one label and equally split others."""
    l,h,r,d = B
    z = x*(a+b*(l*u+h*v))
    w = y*(a+b*(r*u+d*v))
    c = cover(z+w)/(z+w)
    return z*c,w*c


def iterate(n,p,B,T):
    n,p = num(n),num(p)
    B = tuple(map(num,B))
    x = u = n*p
    y = v = n*(1-p)
    for _ in range(T):
        u,v,(x,y) = x,y,pair(x,y,u,v,B)
    return x,y,u,v


def check(case,claim,margin):
    if margin.lo<=0:
        raise ArithmeticError((case,claim,margin.lo/SCALE))
    # Report an outward-rounded bracket for the strictly positive margin.
    return dict(case=case,claim=claim,lower=margin.lo*10**14//SCALE,
                upper=ceil(margin.hi*10**14,SCALE),unit="1e-14")


def bound():
    # All thinnings <= .92 fail. The polynomial through degree 16
    # lower bounds the cost, and in turn dominates its tangent.
    t = num(".2560")
    value,slope,power = num(1),num(0),num(1)
    for j in range(1,17):
        slope += j*power/(j+1)
        power *= t
        value += power/(j+1)
    for end in (0,1):
        yield check("thin","tangent_"+str(end),value+slope*(end-t)-a-num(".92")*b*end)
    for x,r in ((num(".11"),num(1)),(num(".13"),num(1))):
        # On [0,x] the derivative of cost never exceeds 1/[2(1-x)^2],
        # by the termwise bound j/(j+1)<=j/2 in its derivative.
        yield check("collapse","slope_at_"+str(x.lo/SCALE),b*r-num(1)/(2*(1-x)*(1-x)))
        yield check("collapse","below_"+str(x.lo/SCALE),x-cover(x*(a+b*r*x)))
    for name,dens,r in (("full",".44","1"),("above",".25",".93")):
        x = num(dens)
        yield check(name,"strict_increase",cover(x*(a+b*num(r)*x))-x)


def invariant(name,x,y):
    # Own-only, next first density increasing in its own load and
    # decreasing in the other load. The latter has per-capita rate < 1.
    x,y = num(x),num(y)
    first,_ = pair(x,y,x,y,(num(1),num(0),num(0),num(1)))
    yield check(name,"first_inward",first-x)
    yield check(name,"other_shrinks",1-(a+b*y))


def witnesses():
    yield from bound()
    yield from invariant("own",".30",".02")
    yield check("own","shuffle_fails",num(".92")-(num(".94")*num(".94")+num(".06")*num(".06")))
    yield check("own","first_initial",num(".32")*num(".94")-num(".30"))
    yield check("own","other_initial",num(".02")-num(".32")*num(".06"))
    x,y,u,v = iterate(".35",".25",("0","1","1","18/19"),20)
    p,q = x/(x+y),u/(u+v)
    h = num(".93")
    yield check("across","density20",x+y-num(".25"))
    yield check("across","density19",u+v-num(".25"))
    yield check("across","initial_control",num(".92")-(1-num(".25")*num(".25")-num(".75")*num(".75")/19))
    yield check("across","e20",1-p*q-(1-p)*(1-q)/19-h)
    r = (p-q).abs_upper()
    yield check("across","G20",1-p*p-(1-p)*(1-p)/19-2*r*r-h)
    yield from invariant("conflict",".15",".001")
    x,y,u,v = iterate(".3",".66",("1","0","0","1"),200)
    for j,(i,z) in enumerate(((x,y),(u,v))):
        yield check("conflict","good_first_"+str(200-j),i-num(".15"))
        yield check("conflict","good_other_"+str(200-j),num(".001")-z)
    x,y,u,v = iterate(".3",".66",("1","-1/7","-1/7","1"),60)
    yield check("conflict","collapse60",num(".13")-x-y)
    yield check("conflict","collapse59",num(".13")-u-v)
    rate = num(".92")+num(".03")*(1-2*num(".25"))
    yield check("directed","shuffle_grows",rate-h)
    yield check("directed","first_alone_fails",num(".92")-num(".89"))


if __name__=="__main__":
    table(OUT/"certificate.csv",witnesses())
