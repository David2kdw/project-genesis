"""Age-dependent approximation at loss of prism occupancy. See docs/theory/terminal.md."""
from __future__ import annotations

from dataclasses import dataclass
from math import expm1,isfinite,log,sqrt

import numpy as np
from scipy.special import ndtri

from .finite import integer
from .prism import Tilt


@dataclass(frozen=True,slots=True)
class Families:
    mean: float
    pair: float

    def __post_init__(self):
        if not (0.<self.mean<1. and 0.<=self.pair<=self.mean/2.):
            raise ValueError("invalid blank offspring law")

    @classmethod
    def of(cls,model:Tilt):
        u,v,w = model.critical.rule.delivered()[0,-1]
        if abs(v+2*w-model.z.a)>1.e-12 or abs(u+v+w-1)>1.e-12:
            raise ArithmeticError("blank count")
        return cls(v+2*w,w)

    def survival(self,t):
        a,d = self.mean,self.pair
        p = 1.
        for _ in range(integer(t,"age",0,10**6)):
            p *= a-d*p
        return p

    def constant(self,tol=2.e-15):
        """Product with omitted relative loss bounded by tol in exact arithmetic."""
        if not (0.<tol<1.):
            raise ValueError("error tolerance")
        a,d = self.mean,self.pair
        power,p,c = 1.,1.,1.
        for i in range(10**6):
            if d*power/(a*(1.-a))<=tol:
                return c,i
            c *= 1.-d*p/a
            p *= a-d*p
            power *= a
        raise TimeoutError("blank families too close to criticality")

    def timing(self,model:Tilt):
        if abs(self.mean-model.z.a)>1.e-12:
            raise ValueError("different blank rates")
        h = .5/model.J-1./log(self.mean)
        shift = model.nu/(model.J*model.z.kappa)
        return h,shift


def amplitudes(model,K,n,midpoint=True):
    """Quantiles of the clipped equivalent initial bias."""
    K = integer(K,"K")
    n = integer(n,"quadrature bins",1,10**6)
    u = ((np.arange(n)+.5)/n if midpoint else np.arange(n+1)/n)
    return np.minimum(1.,(-model.sigma/sqrt(K))*ndtri((1.-u)/2.))


def scalar(model,K,gap,v,horizon,coefficient=None):
    """Slow plain iteration at chosen initial bias, also for independent checks."""
    K = integer(K,"K")
    horizon = integer(horizon,"horizon",0,10**6)
    c = Families.of(model).constant()[0] if coefficient is None else coefficient
    if not isfinite(c) or c<=0:
        raise ValueError("family correction")
    return np.array([-expm1(-c*K*x[1]) for x in model.curve(gap,v,stop=horizon)])
