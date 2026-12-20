"""Delayed homogeneous persistence boundary and its extinction-time scales.

See docs/theory/saddle.md and saddle-mean.md. The total improvement B
can be specified without identifying the two source and visibility inputs.
"""
from __future__ import annotations

from dataclasses import dataclass,replace
from math import exp,isfinite,log

import numpy as np

from .audience import allocation_noise
from .conventions import Convention
from .finite import integer
from .records import probability
from .traffic import Blind,rates


def useful(rule,B):
    """Equivalent source with all marks disclosed, preserving the count law."""
    rates(rule)
    if not 0.<B<rule.success*rule.reset*(1.-rule.base):
        raise ValueError("requested improvement is infeasible")
    return replace(rule,same=rule.base+B/(rule.success*rule.reset))


def physical(rule,B,h):
    """One realization with visibility h. Equivalent only for single-label counts."""
    h = probability(h)
    if not h:
        raise ValueError("positive visibility required")
    return useful(rule,B/h)


def one_step(rule,service,B,current,previous):
    """Limiting variances per capacity of viable, occupancy-given-viable and final counts."""
    a = rates(rule)[0]
    p = useful(rule,B)
    u,v = probability(current),probability(previous)
    j = p.base+(p.same-p.base)*v
    A = a+B*v
    V = u*(A+2*p.success**2*p.reset*j*(1.-p.setting)-A*A)-B*B*u*u*v*(1.-v)
    W,bias = allocation_noise(service,u*A)
    s,c = service.derivatives(u*A)
    return V,W,s*s*V+W,bias+.5*c*V


@dataclass(frozen=True,slots=True)
class Scales:
    a: float
    B: float
    theta: float
    load: float
    s: float
    beta: float
    alpha: float
    kappa: float
    V: float
    W: float
    U: float
    bias: float
    sigma2: float
    L: float
    D: float
    c: float
    e: float
    t: float
    gamma: float

    @property
    def start_log(self):
        return (1.-self.gamma/self.kappa**2)/3.

    @property
    def end_log(self):
        return -1./log(self.a)

    def window(self,K,lam):
        """Return target B. Feasibility for the operation is checked by useful()."""
        K = integer(K,"capacity",1)
        if not isfinite(lam):
            raise ValueError("nonfinite window input")
        return self.B+lam*self.L/(self.D*self.alpha*K**(2./3.))

    def alternate(self,*,ignore_delay=False,independent=False):
        """Incorrect scales for predeclared diagnostics, at the same physical B."""
        u = self.U
        if independent:
            u += self.s**2*self.B**2*self.theta**3*(1.-self.theta)
        delay = (1.+self.beta) if ignore_delay else 1.
        k = self.kappa*delay
        l = (u/((1.+self.beta)/delay)**2/k)**(1./3.)
        return l,1./(l*k),self.alpha*delay

    def project(self,current,previous,*,corrected=False):
        z = ((current-self.theta)+self.beta*(previous-self.theta))/(1.+self.beta)
        if not corrected:
            return z
        d = current-previous
        return z+self.c/(1.+self.beta)*z*d+self.e/(1.-self.beta**2)*d*d


def coefficients(rule: Convention,service: Blind):
    """All derivatives are at the deterministic tangency. Source strength is retuned."""
    a = rates(rule)[0]
    z = service.boundary(a)
    B,n = z.slope,z.density
    V,W,U,bias = one_step(rule,service,B,n,n)
    s,second = service.derivatives(z.load)
    v = service.retry*exp(-z.load)
    u = 1.+service.retry-v
    third = (1.-n)*(u**3-3*u*v-v)
    beta = s*B*n
    alpha = s*n*n/(1.+beta)
    l = a+2.*B*n
    kappa = -(second*l*l+2*s*B)/(2*(1.+beta))
    sigma2 = U/(1.+beta)**2
    L = (sigma2/kappa)**(1./3.)
    D = 1./(kappa*L)
    j = (beta*(a+B*n)-B*n)/(1.+beta)
    k = B*(beta-1.)/(1.+beta)
    c = (s*k+second*l*j)/(1.+beta)
    e = (-s*B*beta/(1.+beta)**2+second*j*j/2.)/(1.+beta)
    t = (second*l*B+third*l**3/6.)/(1.+beta)
    if abs(s*l-1.)>2.e-13 or min(s,kappa,U,V,L,D)<=0:
        raise ArithmeticError("degenerate saddle")
    return Scales(a,B,n,z.load,s,beta,alpha,kappa,V,W,U,bias,sigma2,L,D,c,e,t,t-kappa*c)


def evolution(rule,service,B,current,previous):
    u,v = probability(current),probability(previous)
    return service.cover(u*(rates(rule)[0]+B*v))


def explicit_sites(rule,B,h):
    """Viable count law given blank or marked assignment, averaging disclosure."""
    p = physical(rule,B,h)
    D = p.delivered()
    blank = D[0,-1]
    return np.stack((blank,blank*(1.-h)+h*D[0,0]))
