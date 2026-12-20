"""Alternating two-site process in the narrow return-window regime.

Notation: u is the dimensionless first wait, z the useful width. All
probabilities refer to eventual depth including the possibility of zero.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from decimal import Decimal, localcontext
from functools import lru_cache

from scipy.optimize import brentq

from .chain import positive
from .finite import integer


@dataclass(frozen=True,slots=True)
class ReturnLaw:
    u: float
    z: float

    def __post_init__(self):
        positive(self.u,zero=True)
        positive(self.z)

    @classmethod
    def from_geometry(cls, rate, life, first, width):
        """first is time to earliest possible arrival, including flight."""
        for value in (rate,life,first,width):
            positive(value)
        a = life-2*first-width
        b = width-a
        if a<0 or b<=0:
            raise ValueError("require 2*first+width <= life < 2*(first+width)")
        return cls(rate*a,rate*b)

    @property
    def mean(self):
        return -math.expm1(-self.u)+self.z*math.exp(-self.u)

    @property
    def even(self):
        return math.exp(-self.u)/(1+self.z)

    def pgf(self,s):
        if not -1<=s<=1:
            raise ValueError("real PGF argument outside [-1,1]")
        k = math.sqrt((1-s)*(1+s))
        d = math.exp(-self.u)
        q = math.exp(-k*self.z)
        sech = 2*q/(1+q*q)
        t = math.tanh(k*self.z)/k if k else self.z
        return -math.expm1(-self.u)*s + d*(sech+s*t)/(1+t)

    def coefficients(self,top: int,precision=None):
        """Power-series division of the closed PGF using decimal arithmetic.

        Use for low depths and cross-check with the independent kernel
        calculation. Not intended for far-tail subtraction in binary floats.
        """
        integer(top,"largest depth",0)
        if precision is None:
            # K^top 1 >= rho^top sin(omega x). Exit at the next step has
            # probability at least exp(-z). Use this scale for guard digits.
            rho_log = mode(self.z,1)[0]
            end_log = .5*math.log(-math.expm1(2*rho_log))
            digits = math.ceil((self.z-top*rho_log-end_log)/math.log(10))
            precision = max(80,digits+40)
        integer(precision,"decimal precision",20)
        with localcontext() as ctx:
            ctx.prec = precision
            z = Decimal(str(self.z))
            e = z.exp()
            w = (-Decimal(str(self.u))).exp()
            c = (e+1/e)/2
            t = (e-1/e)/2
            den = []
            even,odd = [],[]
            for j in range(top//2+1):
                den.append(c+t)
                for series,num in [(even,Decimal(int(j==0))),(odd,t)]:
                    series.append((num-sum(den[i]*series[j-i] for i in range(1,j+1)))/den[0])
                c,t = -z*t/(2*j+2),((2*j+1)*t-z*c)/(2*j+2)
            values = [w*(odd if i%2 else even)[i//2]+(1-w if i==1 else 0)
                      for i in range(top+1)]
        if any(mass<0 or mass>1 for mass in values):
            raise ArithmeticError("PGF lost precision, increase decimal precision")
        return values

    def spectral(self,depth: int,modes: int):
        """Log P(depth reached) and a relative series-truncation bound.

        Bound is relative to the truncated value, ignoring floating error.
        """
        integer(depth,"depth",2)
        integer(modes,"modes")
        z = self.z
        k = depth-1
        lead = mode(z,1)[0]
        scaled = []
        for i in range(1,modes+1):
            log_rho,weight = mode(z,i)
            sign = -1. if i%2==0 and k%2 else 1.
            scaled.append(sign*weight*math.exp(k*(log_rho-lead)))
        total = math.fsum(scaled)
        if total<=0:
            raise ArithmeticError("nonpositive series, add modes or use PGF")
        logq = math.log(total)
        # Norm of the discarded operator, or summable coefficient envelope.
        norm = .5*math.log(-.5*z*math.expm1(-2*z))
        first = norm+k*(mode(z,modes+1)[0]-lead)
        second = (math.log(4/(depth*math.pi))+
                  depth*math.log(z/(math.pi*(modes-.5)))-k*lead)
        return -self.u+k*lead+logq,math.exp(min(first,second)-logq)

    def log_tail(self,depth: int,rtol=1e-10):
        """Use PGF at low depth and a controlled spectral sum at high depth."""
        integer(depth,"depth",0)
        positive(rtol)
        if depth==0:
            return 0.
        if depth==1:
            return math.log(-math.expm1(-self.z-self.u))
        if depth==2:
            return -self.u+2*math.log(-math.expm1(-self.z))-math.log(2.)
        if depth<5:
            # Separate e^-u to avoid cancellation when the initial gate is rare.
            with localcontext() as ctx:
                ctx.prec = 80
                value = 1-sum(ReturnLaw(0.,self.z).coefficients(depth-1))
                if value<=0:
                    raise ArithmeticError("tail too small for PGF subtraction")
                return -self.u+float(value.ln())
        n = 1
        while n<=65536:
            p,bound = self.spectral(depth,n)
            if bound<=rtol:
                return p
            n *= 2
        raise ArithmeticError("insufficient spectral precision")


@lru_cache(maxsize=65536)
def mode(z: float,i: int):
    """Log modulus of eigenvalue i, and weight in the tail expansion."""
    positive(z)
    integer(i,"index")
    omega = brentq(lambda t:t+math.atan(t/z)-i*math.pi,(i-.5)*math.pi,i*math.pi,
                   xtol=1e-15)
    r = math.hypot(z,omega)
    log_rho = -.5*math.log1p((omega/z)**2)
    addition = 1+z/r if i%2 else (omega/r)*(omega/(z+r))
    return log_rho,2*z*addition/(z*z+omega*omega+z)


def saddle(alpha,depth):
    """Leading optimum z+1 and log probability, for fixed positive alpha."""
    positive(alpha)
    integer(depth,"depth",2)
    y = (math.pi**2*(depth-1)/alpha)**(1/3)
    return y,math.log(4/y)+alpha-1.5*alpha*y


def optimal(alpha,depth):
    """Numerical maximizer over constant z at fixed positive ratio u/z.

    Analytic uniqueness follows from log concavity. A trial at the asymptotic
    scale improves the upper endpoint using q <= exp(-alpha*z).
    """
    from scipy.optimize import minimize_scalar
    positive(alpha)
    integer(depth,"depth",2)
    if depth==2:
        z = math.log1p(2/alpha)
        return z,ReturnLaw(alpha*z,z).log_tail(2)

    def objective(log_z):
        z = math.exp(log_z)
        return -ReturnLaw(alpha*z,z).log_tail(depth)

    low = depth/(depth+alpha)
    y,_ = saddle(alpha,depth)
    at = math.log(max(low,y-1))
    high = min(depth/alpha,objective(at)/alpha)*(1+1.e-10)
    sol = minimize_scalar(objective,method="bounded",
                          bounds=(math.log(low),math.log(high)),
                          options={"xatol":1.e-11})
    if not sol.success:
        raise ArithmeticError(sol.message)
    return math.exp(sol.x),-sol.fun
