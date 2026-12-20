"""F4. Anonymous placement at finite load. See docs/theory/offers.md."""
from __future__ import annotations

from dataclasses import dataclass, replace
from math import exp, expm1, isfinite, sqrt

import numpy as np

from .conventions import Binary, Convention, critical_local, fluid, moments


def acceptance(load, service):
    if service not in ("matching","collision","reciprocal"):
        raise ValueError("unknown allocation rule")
    if not isfinite(load) or load<0:
        raise ValueError("expected a finite nonnegative load")
    if not load:
        return 1.
    if service == "matching":
        return min(1.,1/load)
    if service == "collision":
        return -expm1(-load)/load
    return 1/(1+load)


def census_update(rule, census, service="collision", *, mode="normal", shuffle=False):
    """Full-type deterministic update. Reciprocal has a specified fluid law only."""
    placement = fluid(rule, census, mode=mode)
    free = 1.-placement.reserved.sum()
    if free>0 and placement.served>0:
        proposals = placement.pooled.sum()/placement.served
        factor = acceptance(proposals/free, service)/placement.served
        z = placement.reserved+placement.pooled*factor
    else:
        z = placement.reserved
        acceptance(0,service)
    if shuffle and z.sum()>0:
        return z.sum(axis=2, keepdims=True)*(z.sum(axis=(0,1))/z.sum())
    return z


def update(op, y, service="collision"):
    """Signed derivative-free iteration, unnormalized by activity."""
    n,t,d,f,w,r,u,k = y
    h,j,v = op.h, op.j, op.nu
    m,l = op.pool
    H,S = h*n+j*t, m*n+l*t
    if not H<1.:
        if service not in ("matching","collision","reciprocal"):
            raise ValueError("unknown allocation rule")
        c, signal = 0.,0.
    else:
        c = acceptance(S/(1-H), service)
        signal = c*((1-h)*w-j*u)/(1-H)
    a,b = h+c*m,j+c*l
    return (a*n+b*t, v*(h*d+j*f+signal*(m*r+l*k)), v*v*(a*d+b*f),
            v*(H+signal*(m*w+l*u)), v*(a*w+b*u), v*(a*r+b*k),
            v*v*(h*r+j*k+signal*(m*d+l*f)), h*w+j*u+signal*S)


def _family(rule):
    if replace(rule,change=.003,local=.6)!=Convention() or not 0<rule.change<=.02:
        raise ValueError("bounds require binary defaults with error in (0,.02]")


@dataclass(frozen=True, slots=True)
class Score:
    alpha: float
    beta: float
    delta: float
    theta: float

    @classmethod
    def given(cls, rule: Convention):
        _family(rule)
        op = Binary.given(replace(rule, local=1.))
        s = (1-op.a)/op.h
        alpha = op.b+s*op.j
        g = 1-op.nu**2*op.a
        W = op.nu**2*op.b*op.h+g*op.j
        R = sqrt(s*g/(W*alpha))
        return cls(alpha, alpha*R*op.h/g, s/R, rule.local/critical_local(rule))

    def linear(self, y):
        n,t,d,f = y[:4]
        return n+self.alpha*t+self.theta*(self.beta*d+self.delta*f)

    def value(self, y):
        if self.theta>1+1.e-12:
            raise ValueError("decrease is only certified through the threshold")
        return self.linear(y)*exp(.23*y[0])


def critical_loss(rule, service="collision"):
    """Quadratic density coefficient at the dilute threshold, holding error fixed."""
    if service not in ("collision", "reciprocal"):
        raise ValueError("a first-order small-load loss is required")
    at = replace(rule, local=critical_local(rule))
    weight = Score.given(at)
    op = Binary.given(at)
    t = (1-op.a)/op.b
    f = op.nu*(op.h+op.j*t)
    d = op.nu**2*op.b*f/(1-op.nu**2*op.a)
    m,l = op.pool
    N = m+l*t
    kappa = .5 if service=="collision" else 1.
    return kappa*N*(N+op.nu**2*weight.beta*(m*d+l*f))/weight.linear((1.,t,d,f))


def fluid_history(rule, service="collision", opening="fair", density=1.):
    """Iterator over the signed fluid history, beginning before any renewals."""
    if opening not in ("fair","aligned","opposed","slight"):
        raise ValueError("unknown start")
    bias = {"fair":0.,"aligned":1.,"opposed":1.,"slight":1.e-5}[opening]
    census = rule.founders(bias,density)
    if opening=="opposed":
        census = census[:,::-1]
    if opening=="fair":
        y = (density,0.,0.,0.,0.,0.,0.,0.)
    else:
        y = tuple(map(float,moments(census)))
    op = Binary.given(rule)
    while True:
        yield y
        y = update(op,y,service)
