"""Remaining mean for a deterministic change of the read cost.

Solve scalar resolvent equations on the angular grid. This is a separate
calculation from the time stepping in experiments.parts_clock.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import exp, factorial, inf, lgamma, log, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.linalg import solve_banded
from scipy.special import erfc
from scipy.sparse import coo_matrix

from .finite import integer
from .parts import Cost


@dataclass(frozen=True,slots=True)
class Clock:
    rate: float
    amplitude: float
    terms: np.ndarray  # rows are powers, columns center and entrance
    maxnorms: np.ndarray

    def evaluate(self,t=0.,derivative=0):
        """Return values at the center and the high entrance, in scaled time."""
        j = integer(derivative,"derivative",0,3)
        if t<0 or not np.isfinite(t):
            raise ValueError("time must be finite and nonnegative")
        v = -np.arange(len(self.terms))*self.rate
        return ((v**j)*np.exp(t*v))@self.terms

    def tail(self,derivative=0):
        """Hermite norm bound on the exact, undiscretized series remainder.

        Uses the upper bound 8 for the zero-drift-parameter entrance mean.
        Does not bound errors from the finite-difference solve.
        """
        j = integer(derivative,"derivative",0,3)
        if not self.amplitude:
            return 0.
        power = len(self.terms)
        z = self.amplitude/sqrt(2*self.rate)
        ratio = z/sqrt(power+1)*(1+1/power)**j
        if ratio>=1.:
            return inf
        a = power*log(z)-.5*lgamma(power+1)+j*log(power*self.rate)
        return max(1.e-260,8*sqrt(2)*exp(a)/(1.-ratio))


def integral(cost,start=inf):
    """Reference quadrature for constant nonnegative cost, x=0 or +inf."""
    if not np.isfinite(cost) or cost<0. or start not in (0.,inf):
        raise ValueError("expected a fixed nonnegative penalty and center or entrance")

    def integrand(v):
        w = 1. if start else .5*erfc(-v**3/sqrt(2.))
        return exp(-v**6/6.-2.*cost*v*v)*w
    y,error = quad(integrand,0.,6.,epsabs=1.e-13,epsrel=5.e-13)
    if error>2.e-10:
        raise ArithmeticError("constant-penalty quadrature")
    return 2*sqrt(2*pi)*y


def derivatives(n,drift,variance):
    """Five-node formulas. Use an upwind bias when drift dominates."""
    h = pi/n
    i = np.arange(1,n+1)
    left = np.where(np.abs(drift)*h>variance,np.where(drift<0,3,1),2)
    left = i-np.clip(i-left,0,n-4)
    j = i[:,None]+np.arange(5)-left[:,None]
    matrices = []
    for d in (1,2):
        y = np.zeros(5)
        y[d] = factorial(d)/h**d
        coeff = np.array([np.linalg.solve(np.vander(np.arange(5)-b,5,increasing=True).T,y)
                          for b in range(5)])
        valid = j!=0
        mat = coo_matrix((coeff[left][valid],(np.broadcast_to(i[:,None],j.shape)[valid]-1,
                                               j[valid]-1)),shape=(n,n))
        matrices.append(mat.tocsr())
    return matrices


def expansion(cost: Cost,bins=2048,degree=320) -> Clock:
    """Terms for lambda(s) = -offset - slope*(1-exp(-rate*s))/rate."""
    n = integer(bins,"angular intervals",16,32768)
    degree = integer(degree,"degree",0,2048)
    if cost.slope and not cost.rate:
        raise ValueError("this expansion requires saturation")
    if n%2:
        raise ValueError("center must be on mesh")
    b = cost.slope/cost.rate if cost.rate else 0.
    r = cost.rate
    cmax = cost.offset+b
    z = (np.arange(n)-(n//2-1))*pi/n
    s,c = np.sin(z),np.cos(z)
    c[-1] = 0.
    drift = -s*s-s*c**3-cmax*c*c
    diff = .5*c**4
    x,y = derivatives(n,drift,diff)
    minus = x.multiply(-drift[:,None])+y.multiply(-diff[:,None])
    m = minus.tocoo()
    mat = np.zeros((9,n))
    mat[4+m.row-m.col,m.col] = m.data
    diag = mat[4].copy()
    terms = np.zeros((degree+1,2))
    norms = np.zeros(degree+1)
    rhs = np.ones(n)
    for j in range(degree+1):
        mat[4] = diag+j*r
        f = solve_banded((4,4),mat,rhs,check_finite=False)
        terms[j] = f[n//2-1],f[-1]
        norms[j] = np.max(np.abs(f))
        if not b:
            break
        rhs = b*c*c*(x@f)
    if not np.isfinite(norms).all():
        raise ArithmeticError("failed resolvent")
    return Clock(r,b,terms,norms)
