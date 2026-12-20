"""Matched regular reciprocal filters. Compatible interpretation, no self edge."""
from __future__ import annotations

from dataclasses import dataclass
from math import expm1,sqrt
import numpy as np

from .conventions import Convention
from .traffic import rates

GRAPHS = ("triples","squares")
KAPPA = 11./12
SIZE = 36


def adjacency(kind):
    """Label order interleaves pairs in a square. The plus triples come first."""
    a = np.arange(SIZE)
    x,y = a[:,None],a[None,:]
    if kind=="squares":
        return ((x//4!=y//4)|((x^1)==y)).astype(float)
    if kind=="triples":
        return (x//3!=y//3).astype(float)
    raise ValueError("unknown regular graph")


def groups(kind):
    i = np.arange(SIZE)
    if kind=="triples":
        return np.where(i<18,1,-1)
    if kind=="squares":
        return np.where((i//2)%2==0,1,-1)
    raise ValueError("unknown regular graph")


def factor(kind):
    if kind not in GRAPHS:
        raise ValueError("unknown regular graph")
    return 1./36 if kind=="squares" else -1./12


def components(kind,p):
    """Coordinates used to split the deviation from common exposure."""
    x = np.asarray(p)
    if (x.shape[-1:]!=(SIZE,) or not np.isfinite(x).all()
        or np.any(x<0.) or np.any(np.abs(x.sum(-1)-1)>1.e-12)):
        raise ValueError("require 36 shares")
    if kind=="triples":
        y = x.reshape((*x.shape[:-1],12,3))
        return (y.sum(-1)-1./12,)
    if kind!="squares":
        raise ValueError("unknown graph")
    y = x.reshape((*x.shape[:-1],9,2,2))
    z = y.sum(-1)
    w = (y[...,0]-y[...,1]).reshape((*x.shape[:-1],18))
    return z.sum(-1)-1./9,z[...,0]-z[...,1],w


def contribution(kind,p,q):
    """One bilinear term per nonzero contrast eigenspace, in exposure units."""
    u,v = components(kind,p),components(kind,q)
    factors = (-1.,) if kind=="triples" else (-.75,.25,-.5)
    return tuple(t*(x*y).sum(-1) for x,y,t in zip(u,v,factors))


def reduce(rule: Convention,kind,T,s=0.,old=0.,n=.35,m=.35):
    a,b = rates(rule)
    d = factor(kind)
    if min(n,m)<=0 or max(n,m)>1 or max(abs(s),abs(old))>1:
        raise ValueError("invalid composition")
    for t in range(T+1):
        e = KAPPA+d*s*old
        G = KAPPA+d*s*s-.5*(s-old)**2
        yield t,n,m,s,old,e,G
        v = a+b*m*e
        s,old = s+(1.-s*s)*b*m*d*old/v,s
        n,m = -expm1(-n*v),n


def classify(rule,kind,s,old=0.,T=5000):
    for t,n,m,y,w,e,G in reduce(rule,kind,T,s,old):
        if max(n,m)<.13:
            return -1,t
        if min(e,G)>.93 and min(n,m)>.25:
            return 1,t
    return 0,T


def noise(rule: Convention,n,m,mu):
    """Linearized next share and total density variances multiplied by capacity."""
    a,b = rates(rule)
    z = KAPPA*m
    p = rule.base+z*(rule.same-rule.base)
    g = a+b*z
    P = n*g
    a1 = -expm1(-P)
    variance = g+2*rule.success**2*rule.reset*p*(1.-rule.setting)-g*g
    var_t = n*variance-b*b*n*n*KAPPA*KAPPA*m*(1.-m)
    var_contrast = n*variance/SIZE-b*b*n*n*m*mu**2/SIZE**3
    d_share = var_contrast/(P*P)+(1.-a1/P)/(SIZE*a1)
    y = 1.-a1
    u = y*y*var_t+y-(1.+P)*y*y
    return d_share,u


@dataclass(frozen=True)
class Seed:
    t: int
    n: float
    amplitude: float
    variance: float
    sigma: float


def effective(rule: Convention,T):
    """Project noise along each positive square mode to equivalent date-zero size."""
    a,b = rates(rule)
    v,r,w = 0.,0.,0.
    l,h = 1.,0.
    for t,n,m,_,_,_,_ in reduce(rule,"squares",T):
        yield Seed(t,n,l,v,6.*sqrt(v)/l)
        C = b*m/(SIZE*(a+b*KAPPA*m))
        D,_ = noise(rule,n,m,1)
        l,h = l+C*h,l
        v,r,w = v+2*C*r+C*C*w+D,v+C*r,v
