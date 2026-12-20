"""C4i. Outward integer enclosures of three limiting constants.

All bounds here use exact integer operations. No transcendental or
floating-point values are used to decide signs. See docs/theory/treezero.md.
"""
from __future__ import annotations

from dataclasses import dataclass

from .common import table
from .treezero import root_floor,OUT


T = 10**140
STEPS_W = 80
STEPS_S = 40


def ceil_ratio(x,y):
    return -((-x)//y)


@dataclass(frozen=True)
class I:
    """An interval [l/T,h/T] on a fixed integer mesh."""
    l: int
    h: int

    def __post_init__(self):
        if type(self.l) is not int or type(self.h) is not int or self.h<self.l:
            raise ValueError("bad interval")

    def __add__(self,other):
        return I(self.l+other.l,self.h+other.h)

    def __sub__(self,other):
        return I(self.l-other.h,self.h-other.l)

    def __mul__(self,other):
        p = [a*b for a in (self.l,self.h) for b in (other.l,other.h)]
        return I(min(p)//T,ceil_ratio(max(p),T))

    def __truediv__(self,other):
        if other.l<=0 or self.l<0:
            raise ValueError("division requires numerator >=0, denominator >0")
        return I(self.l*T//other.h,ceil_ratio(self.h*T,other.l))

    def __pow__(self,d):
        if self.l<0 or type(d) is not int or d<1:
            raise ValueError("nonnegative interval and positive integer power needed")
        if d<=4:
            w = T**(d-1)
            return I(self.l**d//w,ceil_ratio(self.h**d,w))
        half = self**(d//2)
        return (half*half) if d%2==0 else half*half*self

    def root(self,d):
        if self.l<0 or type(d) is not int or d<1:
            raise ValueError("expected positive degree and nonnegative interval")
        w = T**(d-1)
        return I(root_floor(self.l*w,d),root_floor(self.h*w,d)+1)


def const(a,d=1):
    return I(a*T//d,ceil_ratio(a*T,d))


ONE = const(1)
M = ONE+const(2).root(2)
P = M/const(4)
INV = ONE/M
Q = INV**4
RHO = INV**2
D = Q*RHO/(ONE-RHO)
SCALE = M/(M-ONE)
W2 = ONE+(ONE-P)/(M-ONE)  # 1+Var(Z1)/(m*(m-1))
C = const(6)*P**2


def iterate(x,k):
    for _ in range(k):
        if not 0<=x.l<=x.h<=T:
            raise ArithmeticError("iterate escaped [0,1]")
        x = (ONE-P+P*x)**4
    return x


def laplace(h):
    """Use E W=1, E W^2=W2 to enclose phi(h/m^j), propagate to phi(h)."""
    z = h/M**STEPS_W
    low = ONE-z
    high = low+z**2*W2/const(2)
    return iterate(I(low.l,high.h),STEPS_W)


def schroeder(x):
    """S(x) = lim (G^k(x)-q)/rho^k. Positive increasing lower sequence."""
    z = iterate(x,STEPS_S)-Q
    if z.l<=0:
        raise ArithmeticError("positive distance needed")
    s = z/RHO**STEPS_S
    rate = RHO+C*z
    e = C*z/(RHO*(ONE-rate))
    high = s/(ONE-e)
    return I(s.l,high.h)


def residual(t,phase):
    """phase=0,1,2 represents delta=phase/3. rho^delta=m^(-2*delta)."""
    if phase not in (0,1,2):
        raise ValueError("phase must be 0,1,2")
    v = ONE if phase==0 else (INV**phase).root(3)
    return v**2*schroeder(laplace(SCALE*t*v))-D*t


def bracket(phase,decimals=14):
    unit = 10**decimals
    lo,hi = unit//100,unit*100
    if residual(const(lo,unit),phase).l<=0 or residual(const(hi,unit),phase).h>=0:
        raise ArithmeticError("initial signs not resolved")
    while hi-lo>1:
        mid = (lo+hi)//2
        d = residual(const(mid,unit),phase)
        if d.l>0:
            lo = mid
        elif d.h<0:
            hi = mid
        else:
            raise ArithmeticError("undecided sign")
    left,right = (residual(const(i,unit),phase) for i in (lo,hi))
    if not left.l>0>right.h:
        raise ArithmeticError("final signs not resolved")
    return dict(n_mod_3=(phase*2)%3,delta_thirds=phase,denominator=unit,lower=lo,upper=hi,
                residual_denominator=T,lower_residual_min=left.l,upper_residual_max=right.h)


def main():
    rows = [bracket(j) for j in (0,2,1)]
    ordered = sorted(rows,key=lambda r:r["lower"])
    for l,h in zip(ordered,ordered[1:]):
        if l["upper"]>=h["lower"]:
            raise ArithmeticError("overlap")
    table(OUT/"phaseproof.csv",rows)


if __name__=="__main__":
    main()
