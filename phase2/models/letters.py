"""Light from outside the origin's causal future. See derivations 59–62.

Units c=1. Exact radial motion, using the exponential of rapidity instead
of time as the control. Fractions remain small for a few appointments.
"""
from fractions import Fraction
from math import log


def retain(a, m, H=1, h=1, *, stop=False):
    """Unbounded deferrals starting at rest. Use rational inputs for exact ties."""
    a, H, h = map(Fraction, (a, H, h))
    if min(H, h) <= 0 or a < 0 or not isinstance(m, int) or m < 0:
        raise ValueError
    if not m:
        return True
    if stop:
        return m <= a*min(H, h)
    if 2*a*h <= 1:
        return False
    x = 1/(2*a*h)
    R = (1+x)/(1-x)
    return R**(m-1) <= 2*a*H*(1-x)


def radial(a, turns, H=1, h=1, *, stop=False):
    """Witnesses for (356). turns are factors by which to decrease z before braking.

    Every factor k determines the proper length of this leg. k may be increased
    on receipt of the lower bound for this leg. Earlier legs are not adjusted.
    The bound K used here is 1/a times powers of R, so the example also
    works without measuring how much the earlier finite trips actually saved.
    """
    a, H, h = map(Fraction, (a, H, h))
    if a <= 0 or min(H, h) <= 0:
        raise ValueError
    lag, lead, z = map(Fraction, (0, 0, 1))
    for i, k in enumerate(turns, 1):
        if not retain(a, i, H, h, stop=stop):
            raise ValueError("not that many unbounded deferrals")
        b = z/Fraction(k) if k > 0 else z
        if stop:
            q = Fraction(1)
        else:
            x = 1/(2*a*h)
            q = ((1+x)/(1-x))**(i-1)*x/(1-x)
        if not 0 < b < min(z, q):
            raise ValueError("choose a later turn")
        lag += (z+q-2*b)/a
        lead += (2/b-1/z-1/q)/a
        low, high = lag/2, min(H, h*q)
        if not low < high:
            raise ArithmeticError("no signal with both bounds")
        elapsed = z*q/b**2     # exp(a * proper duration) for this leg
        delta = (low+high)/2
        yield dict(i=i, k=k, start=z, mid=b, end=q, duration_factor=elapsed,
                   t=(lead+lag)/2, r=(lead-lag)/2, light=delta,
                   proper_duration=(log(elapsed.numerator)-log(elapsed.denominator))/float(a),
                   margin=float(high-low))
        z = q


def atlas(age, a=1., density=.001):
    """Visible volumes in note 63; one trajectory vs selecting from a prior map.

    The coasting envelope is integrated using (376) with its limits computed
    independently of (375). This implementation is for the near-threshold
    regime, including (366), with both clocks set to one. Stop if no route.
    """
    from math import cosh, exp, expm1, pi, sinh
    from scipy.integrate import quad
    from scipy.optimize import brentq

    if not (6 <= age <= 100 and .9 <= a <= 1.1 and density > 0):
        raise ValueError
    p0 = a*age/2
    e = exp(-p0)
    r = 2*(cosh(p0)-1)/a

    def clearance(s):
        return (a-1+(1-s)*exp(s-p0))/a

    gap = clearance(0.)
    if gap <= 0.:
        return dict(margin=0., single=0., directions=0., timing=0., timing_hit=0.)
    single = 2*pi*(1+(1-gap)/r)*gap**2*(1-gap/3)
    directions = 8*pi*gap*((r+1-gap)**2+gap*gap/3)
    end = brentq(clearance, 0., p0)

    def area(s):
        p = p0-s
        radius = 2*(cosh(p)-1+s*sinh(p))/a
        dr = 2*s*cosh(p)/a
        w = clearance(s)
        # Avoid cancellation in 1-z0^2 by using 1-z0 directly.
        delta = 2*w*(1+(1-w)/radius)
        assert 0 <= delta < 1
        return pi*delta*(2-delta)*dr

    timing = quad(area, 0., end, epsabs=0., epsrel=2e-12)[0]
    return dict(margin=gap, single=single, directions=directions, timing=timing,
                timing_hit=-expm1(-density*timing))
