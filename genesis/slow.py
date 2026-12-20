"""Two slowly decaying amplitudes in the small-error critical limit."""
from __future__ import annotations


import numpy as np
from scipy.integrate import solve_ivp

from .conventions import Binary, Convention, moments

OP = Binary.given(Convention(local=1.))
T0 = (1-OP.a)/OP.b
ALPHA = OP.b+(1-OP.a)*OP.j/OP.h
C0 = (1-T0)**2/(1+ALPHA*T0)


def loss_coefficient(service):
    if service not in ("collision", "reciprocal"):
        raise ValueError("unknown congestion law")
    return .5 if service=="collision" else 1.


def components():
    """Two dilute Perron distributions in the zero-error limit."""
    plus = np.zeros((2,2,3))
    plus[0,0,0],plus[0,0,2] = T0,1-T0
    minus = np.zeros_like(plus)
    minus[1,1,1],minus[1,1,2] = T0,1-T0
    return plus,minus


def slow_scores(census):
    """Total and difference of the two projections, with zero weight on wr=-1."""
    n,t,d,f,w,r,u,k = moments(census)
    norm = 2*(1+ALPHA*T0)
    return (n+d+ALPHA*(t+f))/norm,(w+r+ALPHA*(u+k))/norm


def reduced(times, service="collision", *, total=np.inf, tilt=1., start_time=1.e-7):
    """Return scaled density and normalized writer bias, one row per positive time.

    Time is measured in units of the reciprocal odd gap. Infinite starts are
    allowed for a single sign or the exactly balanced trajectory. At finite
    total the inputs are slow scores, not necessarily raw mass and bias.
    """
    times = np.asarray(times,dtype=float)
    kappa = loss_coefficient(service)
    if (times.ndim!=1 or len(times)==0 or not np.isfinite(times).all() or
        times.min()<=0 or not 0<start_time<1.e-2 or not total>0 or not -1<=tilt<=1):
        raise ValueError("invalid time or projected initial condition")
    if tilt==0:
        inverse = 1/total+C0*kappa*times
        return np.column_stack([1/inverse,np.zeros_like(inverse)])
    if total==np.inf:
        if abs(tilt)!=1:
            raise ValueError("nonzero entrance must start at one sign")
        eps = min(times.min()*.1,start_time)
        r0 = C0*(kappa-ALPHA)*eps
        z0 = tilt*(1-eps*(kappa-ALPHA)/(kappa+ALPHA))
    else:
        eps,r0,z0 = 0., 1/total, tilt

    def rhs(_, pair):
        inv,z = pair
        return C0*(kappa-ALPHA*z*z), z*(-1+C0*ALPHA*(1-z*z)/inv)
    result = solve_ivp(rhs, (eps,times.max()), [r0,z0], dense_output=True,
                       method="DOP853",rtol=1.e-11,atol=1.e-14)
    if not result.success:
        raise ArithmeticError(result.message)
    r,z = result.sol(times)
    return np.column_stack([1/r,z])


def delay(service, stop=48.):
    """Numerical delay in scaled inverse density, evaluated at a finite stop."""
    kappa = loss_coefficient(service)
    x,z = reduced([stop],service)[0]
    return stop-1/(C0*kappa*x), z
