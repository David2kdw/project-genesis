"""Critical clocks for equal multipartite access; docs/theory/growing-parts.md."""
from __future__ import annotations

from dataclasses import dataclass
from math import expm1,inf,isfinite

from .saddle import coefficients,physical
from .finite import integer


@dataclass(frozen=True,slots=True)
class Cost:
    """Drift of scalar X at time t is -X^2 - offset - slope * (1-exp(-rate*t))/rate."""
    offset: float
    slope: float = 0.
    rate: float = 0.

    def __post_init__(self):
        if any(q<0 or not isfinite(q) for q in (self.offset,self.slope,self.rate)):
            raise ValueError("only the nonnegative cost family at tangency")

    def at(self,t):
        if t<0 or not isfinite(t):
            raise ValueError("time")
        return self.offset+self.slope*(-expm1(-self.rate*t)/self.rate if self.rate else t)


@dataclass(frozen=True,slots=True)
class Accumulation:
    c: float
    omega: float
    C: float
    D: float
    theta: float
    P: float
    B: float

    def expense(self,gamma,*,stationary=False):
        if gamma<0. or (gamma!=inf and not isfinite(gamma)):
            raise ValueError("nonnegative ratio")
        if not gamma:
            return Cost(0.)
        if stationary:
            return Cost(self.C*self.omega*gamma/(2*self.c))
        return Cost(0.,self.D*self.omega*self.C,2*self.c*self.D/gamma)

    def lag_cost(self,h,m):
        """Stationary linear covariance at fixed h, expressed in units of lambda."""
        h = integer(h,"parts",2)
        m = integer(m,"cube root",1)
        b = self.B*h/(h-1)
        v = self.c/(h-1)
        H = self.omega/h-b*b*self.theta**3/(h**3*self.P**2)
        covariance = H/(v*(1.-v)*(2.+v))
        return Cost(self.C*h*covariance/m)


def accumulation(rule,service):
    z = coefficients(rule,service)
    if z.B>=rule.success*rule.reset*(1.-rule.base):
        raise ValueError("uniform exposure limit infeasible")
    n,P = z.theta,z.load
    V0 = z.V/n+z.B**2*n*n*(1.-n)
    omega = n*V0/P**2+(1.-n/P)/n
    return Accumulation(z.B*n*n/P,omega,z.D*z.alpha*z.B/z.L,z.D,n,P,z.B)


def balanced(rule,service,h):
    h = integer(h,"parts",2)
    z = coefficients(rule,service)
    return physical(rule,z.B,1.-1./h)
