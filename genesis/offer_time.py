"""Critical timing coefficients for the independent-offer model. No fitted rates."""
from __future__ import annotations

from dataclasses import dataclass
from math import atan2, erf, pi, sin, cos, sqrt, exp

import numpy as np
from scipy.integrate import quad
from scipy.special import dawsn

from .conventions import Binary, Convention, critical_local, dilute
from .offers import Score, critical_loss


def boundary(error):
    if not 0 <= error <= .02:
        raise ValueError("coefficient range is [0,.02]")
    op = Binary.given(Convention(local=1.))
    t = (1-op.a)/op.b
    lam = critical_local(Convention(change=error)) if error else t/(op.h+op.j*t)
    return Convention(change=error,local=float(lam))


def gap(rule):
    """One minus the Perron root of the odd low-density block."""
    op = Binary.given(rule)
    root = (op.a+op.j+sqrt((op.a-op.j)**2+4*op.b*op.h))*.5
    return 1-op.nu*root


def unit_mean(x=np.inf):
    """Equation (3) in units of inverse sigma times inverse sqrt(B)."""
    if x == np.inf:
        return pi**1.5/2
    if x==0:
        return 0.
    if not x>0:
        raise ValueError("negative or invalid size")
    def integrand(t):
        return erf(x*cos(t)/sin(t))
    pivot = atan2(x,1.)
    return sqrt(pi)*quad(integrand,0.,pi/2,points=[pivot],epsabs=2e-12,epsrel=1e-12)[0]


def unit_second(x=np.inf):
    """Second raw moment in the same universal scaling."""
    if x==0:
        return 0.
    if not x>0:
        raise ValueError("negative or invalid size")

    def inner(y):
        return unit_mean(y)*dawsn(y)/y
    term = quad(inner,0.,x,epsabs=1.e-10,epsrel=1.e-10)[0]
    if x<np.inf:
        def upper(y):
            return unit_mean(y)*exp(-(y-x)*(y+x))/y
        term += dawsn(x)*quad(upper,x,np.inf,epsabs=1.e-10,epsrel=1.e-10)[0]
    return 4*term


@dataclass(slots=True)
class Critical:
    rule: Convention
    weights: np.ndarray
    mix: np.ndarray
    variance: float
    loss: float

    @property
    def scale(self):
        """Asymptotic unit of time measured in sqrt(K) rounds."""
        return 1/sqrt(self.variance*self.loss)

    def size(self, fractions):
        """Input is counts / sqrt(K), not fractions per full capacity."""
        return float(np.sum(self.weights*fractions)*sqrt(self.loss/self.variance))

    def mean(self, start=np.inf):
        return self.scale*unit_mean(start)


def constants(error):
    r = boundary(error)
    op = Binary.given(r)
    base = Binary.given(Convention(local=1.))
    t0 = (1-op.a)/op.b
    w,rd,k = np.indices(r.size)
    x = np.where(w==rd, 1, -1)
    y = np.where(k==2,0,np.where(k==rd,1,-1))
    if error:
        # Fold the two signs before solving. The unfurled odd eigenvalue
        # approaches one quadratically, making a raw eigensolve inaccurate.
        even = Score.given(r)
        weight = 1+even.alpha*y+even.beta*x+even.delta*x*y
        M = dilute(r).reshape(12,2,2,3)
        sym = M[:6,0]+M[:6,1,::-1][:,:,[1,0,2]]
        mat = np.eye(6)-sym.reshape(6,6).T
        mat[0] = 1.
        p = np.linalg.solve(mat,np.eye(6)[0]).reshape(2,3)/2
        mix = np.stack([p,p[::-1][:,[1,0,2]]])
        loss = critical_loss(r)
    else:
        alpha = op.b+(1-op.a)*base.j/base.h
        weight = (1+x)*(1+alpha*y)
        mix = np.zeros(r.size)
        mix[0,0,0],mix[0,0,2] = t0,1-t0
        loss = (1-t0)**2*(.5-alpha)/(1+alpha*t0)
    weight = weight/np.sum(mix*weight)
    if (np.max(abs((mix.ravel()@dilute(r)).reshape(r.size)-mix))>1.e-13 or
            np.min(mix)<-1.e-14):
        raise ArithmeticError("Perron normalization failed")
    mu = r.mutation
    h,pool = r.shares()
    both = r.delivered()[...,2]
    variance = 0.
    for i,j,k in np.ndindex(r.size):
        settings = np.outer(mu[i],mu[j])
        local,blank = weight[:,:,i], weight[:,:,2]
        a,b = np.sum(settings*local),np.sum(settings*blank)
        mean = h[j,k]*a+pool[j,k]*b
        if abs(mean-weight[i,j,k])>1.e-13:
            raise ArithmeticError("invalid dilute weight")
        second = (h[j,k]*np.sum(settings*local**2)+pool[j,k]*np.sum(settings*blank**2)
                  +2*both[j,k]*b*(r.local*a+(1-r.local)*b))
        variance += mix[i,j,k]*(second-mean**2)
    return Critical(r,weight,mix,float(variance),float(loss))
