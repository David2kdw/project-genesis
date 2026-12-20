"""Outward interval witnesses on the signed triangular-prism slice.

A 50-decimal integer lattice. All state updates are monotone in their
arguments on the nonnegative slice. All raw source probabilities are exact
terminating decimals in the certificate.
"""
from fractions import Fraction
from functools import lru_cache

from .moving_proof import quantities
from .provision_proof import SCALE,num,ceil,cover

D = 10**50


def fixed(x):
    q = Fraction(str(x))*D
    if q.denominator!=1:
        raise ValueError("nonterminating input")
    return q.numerator


def down(a,b):
    return a//b


def exp_cover(z,up):
    """Outward 1-exp(-z) at nonnegative integer z in units of D."""
    if not 0<=z<=2*D:
        raise ValueError("outside Taylor bound")
    # Terms are decreasing from j=1. Even partial sums are lower bounds
    # and odd sums upper bounds. Round each term in the required direction.
    ans = 0
    lo,hi = z,z
    for j in range(1,62 if up else 61):
        if j%2:
            ans += hi if up else lo
        else:
            ans -= lo if up else hi
        # Propagate both ends, independently of the sign of the next term.
        den = D*(j+1)
        lo = lo*z//den
        hi = ceil(hi*z,den)
    return ans


def endpoint(a,B,n,m,s,w,up):
    divide = ceil if up else down
    numerator = B*m
    base = 3*(a*D+numerator)
    den = base*D*D+numerator*s*w
    z = divide(n*den,3*D**4)
    sign = divide((s*base+w*numerator)*D*D,den)
    # For a blind retry S(z)=1-exp(-(2z-(1-exp(-z)))).
    # The inner function is increasing, and the inside coverage subtracted.
    r = 2*z-exp_cover(z,not up)
    if not 0<=sign<=D:
        raise ArithmeticError("sign rounding")
    return exp_cover(r,up),n,sign,s


@lru_cache
def constants(setting):
    v = quantities(3,1,setting)
    theta,B = v["theta"],v["B"]
    base = num(".99")*(1+num(".97")*(num(".125")-num(setting)))
    low = num(".06" if Fraction(setting)==Fraction(".13") else ".09")
    z = low*(base+4*B*low/3)
    if (low-cover(2*z-cover(z))).lo<=0 or low.hi>=theta.lo:
        raise ArithmeticError("collapse threshold")
    a = base.lo*D//SCALE
    if base.lo!=base.hi or a*SCALE!=base.lo*D:
        raise ArithmeticError("blank coefficient not exact")
    return (a,theta.lo*D//SCALE,ceil(theta.hi*D,SCALE),B.lo*D//SCALE,
            ceil(B.hi*D,SCALE),low.lo*D//SCALE)


def witness(setting,same,cut,above,limit=5000):
    if not 0<=cut<=D:
        raise ValueError("nonnegative initial bias expected")
    a,theta_lo,theta_hi,B_lo,B_hi,low = constants(setting)
    B = fixed(Fraction(".99")*Fraction(".97")*(Fraction(same)-Fraction(".125"))/2)
    if not 0<B<B_lo or 4*B<=3*B_hi:
        raise ArithmeticError("outside intended subcritical range")
    # A high witness only needs lower trajectories. A collapse witness uses
    # upper trajectories. Initial and reference thresholds round oppositely.
    n = m = theta_lo if above else theta_hi
    s,w = cut,0
    for i in range(1,limit+1):
        n,m,s,w = endpoint(a,B,n,m,s,w,not above)
        density = (min(n,m)-theta_hi if above else low-max(n,m))
        if density<=0:
            continue
        effective = B*(3*D*D+s*w)//(3*D*D)
        if above and effective<=B_hi:
            continue
        return i,density,effective-B_hi if above else None
    raise ArithmeticError("unresolved comparison")


def enclose(setting,same,nominal):
    """Two exact finite-time certificates on opposite sides of a computed cut."""
    center = Fraction(str(nominal))*D
    s = center.numerator//center.denominator
    margin = ceil(s,10**7)+1
    lo,hi = s-margin,s+margin
    tl,dl,_ = witness(setting,same,lo,False)
    th,dh,eh = witness(setting,same,hi,True)
    if (hi-lo)*10**4>lo:
        raise ArithmeticError("bracket too wide")
    return dict(lower=lo,upper=hi,denominator=D,collapse=tl,collapse_margin=dl,
                high=th,high_margin=dh,effective_margin=eh)
