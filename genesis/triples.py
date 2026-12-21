"""Point inversion, asymptotic variances and simultaneous bounds on three visits.

See docs/theory/intervals.md §§7–8. Populations are replicated resolution cells.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import isfinite

import numpy as np
from scipy.special import betaincinv,betainccinv

from .intervals import difference,matrices,overlaps


def _counts(c):
    a = np.asarray(c)
    if (a.ndim<1 or a.shape[-1]!=8 or a.dtype.kind not in "ui" or np.any(a<0)
           or np.any(a>2**52) or np.any(a.sum(axis=-1)==0) or np.any(a.sum(axis=-1)>2**52)):
        raise ValueError("need positive total sample <=2^52 in eight nonnegative integer bins")
    return a.astype(np.int64)


@dataclass(frozen=True, slots=True)
class Estimates:
    q: np.ndarray
    s: np.ndarray
    w: np.ndarray
    no_silence: np.ndarray
    no_pair: np.ndarray
    bad_ratio: np.ndarray
    negative: np.ndarray


def fit(counts,tol=1.e-13):
    """Retain raw ratios, even when incompatible. Flags classify failures in order."""
    a = _counts(counts)
    if tol<0 or not isfinite(tol):
        raise ValueError("invalid tolerance")
    no_silence = a[...,0]==0
    t = a/a.sum(axis=-1,keepdims=True)
    t = np.where(no_silence[...,None],np.eye(8)[0],t)
    h = overlaps(t)
    miss = (h[...,5]<=tol)&~no_silence
    q = np.full(t.shape[:-1],np.nan)
    s = q.copy()
    np.divide(h[...,7],h[...,5],out=q,where=~miss & ~no_silence)
    np.divide(h[...,5]**2,h[...,7]*h[...,1],out=s,
              where=(h[...,7]>tol)&(h[...,1]>tol)&~miss&~no_silence)
    bad = ~miss&~no_silence&((q<=0)|(q>1+tol))
    ok = ~(miss|no_silence|bad)
    qp = np.where(ok,q,1.)
    c = np.zeros(t.shape[:-1]+(3,3))
    for i in range(3):
        c[...,i,i] = h[...,1<<i]/qp
        for j in range(i+1,3):
            c[...,i,j] = h[...,(1<<i)|(1<<j)]/qp**2
    w = difference(c)
    negative = ok & (np.min(w,axis=(-1,-2)) < -tol)
    return Estimates(q,s,np.where(ok[...,None,None],w,np.nan),no_silence,miss,bad,negative)


def variances(p):
    """Per-cell variances in the limiting normal approximation at a model law."""
    t = np.asarray(p,float)
    if t.shape!=(8,):
        raise ValueError("need one three-visit table")
    h = overlaps(t)
    if min(h[5],h[7],h[1])<=0:
        raise ValueError("positive spanning intensity required")
    q = h[7]/h[5]
    s = h[5]**2/(h[7]*h[1])
    void,alt = matrices(3)
    v = t@void
    # Per-word influence functions avoid subtracting large covariance terms.
    direction = np.array([(alt[:,7]-q*alt[:,5])/h[5],
                   s*(2*alt[:,5]/h[5]-alt[:,7]/h[7]-alt[:,1]/h[1])])
    influence = (1.-void/v)@direction.T
    return t@(influence**2)


@dataclass(frozen=True, slots=True)
class Bounds:
    qlo: np.ndarray
    qhi: np.ndarray
    slo: np.ndarray
    shi: np.ndarray
    reject: np.ndarray

    def covers(self,q,s):
        return (~self.reject & (self.qlo<=q)&(self.qhi>=q)&(self.slo<=s)&(self.shi>=s))


def _ratio(a,b,default):
    shape = np.broadcast_shapes(np.shape(a),np.shape(b))
    return np.divide(a,b,out=np.full(shape,float(default)),where=b>0)


def _clopper(k,n,alpha):
    # Both tails via inverse functions, without evaluating 1-alpha.
    lo = np.where(k>0,betaincinv(np.maximum(k,1),n-k+1,alpha/2),0.)
    hi = np.where(n>k,betainccinv(k+1,np.maximum(n-k,1),alpha/2),1.)
    if not np.isfinite(lo+hi).all() or np.any(hi<lo):
        raise ArithmeticError("failed to compute binomial bounds")
    return lo,hi


def _restrict(ilo,ihi,jlo,jhi,klo,khi,reject):
    """i=h1,j=h13,k=h123. Unbounded denominators receive safe outer limits."""
    qlo = _ratio(klo,jhi,0.)
    qhi = np.minimum(1.,_ratio(khi,jlo,np.inf))
    slo = _ratio(jlo**2,khi*ihi,0.)
    shi = np.minimum(1.,_ratio(jhi**2,klo*ilo,np.inf))
    reject = (reject|(qlo>qhi)|(slo>shi)|(jhi<=0)|(ihi<=0)|(khi<=0))
    return Bounds(qlo,qhi,slo,shi,reject)


def confidence(counts,alpha=.05,*,method="hits"):
    """Joint confidence for q and survival s among spells at date one.

    Requires positive spanning intensity in the population. method='void'
    is the separate seven-void benchmark. Floating-point binomial quantiles.
    """
    a = _counts(counts)
    if not isfinite(alpha) or not 1.e-10<=alpha<1.:
        raise ValueError("unsupported error probability")
    n = a.sum(axis=-1,keepdims=True)
    u = np.arange(8)[:,None]
    v = u[:,0][None,1:]
    if method=="void":
        lo,hi = _clopper(a@((u&v)==0).astype(np.int64),n,alpha/7.)
        with np.errstate(divide="ignore"):
            l,h = -np.log(hi),-np.log(lo)
        plus,minus = [0,1,3,6],[2,4,5]
        return _restrict(l[...,0],h[...,0],
                    np.maximum(0.,l[...,0]+l[...,3]-h[...,4]),
                    h[...,0]+h[...,3]-l[...,4],
                    np.maximum(0.,l[...,plus].sum(-1)-h[...,minus].sum(-1)),
                    h[...,plus].sum(-1)-l[...,minus].sum(-1),np.zeros(n.shape[:-1],bool))
    if method!="hits":
        raise ValueError("unknown confidence method")
    lo,hi = _clopper(a@((u&v)==v).astype(np.int64),n,alpha/7.)
    def unpack(x):
        return np.moveaxis(x[..., [0,1,3,2,4,5,6]],-1,0)
    a0,b0,c0,d0,e0,f0,g0 = unpack(lo)
    a1,b1,c1,d1,e1,f1,g1 = unpack(hi)
    x0,y0,z0 = 1.-a1,1.-b1,1.-c1
    x1,y1,z1 = 1.-a0,1.-b0,1.-c0
    u0 = np.maximum(0.,1-a1-b1-c1+d0+e0+f0-g1)
    u1 = np.minimum(1.,1-a0-b0-c0+d1+e1+f1-g0)
    r0,s0,t0 = (np.maximum(0.,j) for j in (d0-a1*b1,e0-a1*c1,f0-b1*c1))
    r1,s1,t1 = d1-a0*b0,e1-a0*c0,f1-b0*c0
    fail = (r1<0)|(s1<0)|(t1<0)|(u1<=0)
    r1,s1,t1 = (np.maximum(0.,j) for j in (r1,s1,t1))
    k0 = g0-a1*f1-b1*e1-c1*d1+2*a0*b0*c0
    k1 = g1-a0*f0-b0*e0-c0*d0+2*a1*b1*c1

    def extra(r,s,t,x,y,z,default):
        return (_ratio(r*s,x,default)+_ratio(r*t,y,default)+_ratio(s*t,z,default)
                +_ratio(r*s*t,x*y*z,default))

    h0 = np.maximum(0.,k0+extra(r0,s0,t0,x1,y1,z1,0.))
    h1 = k1+extra(r1,s1,t1,x0,y0,z0,np.inf)
    with np.errstate(divide="ignore"):
        return _restrict(-np.log1p(-a0),-np.log1p(-a1),
                    np.log1p(_ratio(s0,x1*z1,0.)),np.log1p(_ratio(s1,x0*z0,np.inf)),
                    np.log1p(_ratio(h0,u1,0.)),
                    np.log1p(_ratio(np.maximum(0.,h1),u0,np.inf)),fail|(h1<=0))
