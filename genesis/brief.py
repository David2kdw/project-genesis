"""I1c. Duration information, recovery by pairs and joint survey bounds."""
from __future__ import annotations

from dataclasses import dataclass
from math import expm1,log,isfinite

import numpy as np

from .finite import integer
from .records import probability
from .triples import _counts,_ratio,_clopper,Bounds


@dataclass(frozen=True, slots=True)
class Short:
    short_mass: float
    fraction: float
    duration: int | None


def calibrated(arrivals,dates,minimum,size,beta=.05):
    """Bound fraction of middle-date intensity present at neither neighbor.

    Minimum first-empty age from size histories (horizon+1 for censoring).
    Temporal stationarity of incidence not required. Durations iid and
    independent of arrival. See docs/theory/short-calendars.md, (3) and (4).
    """
    m = integer(minimum,"smallest date",1,10**14)
    n = integer(size,"histories",1,10**14)
    if not isfinite(beta) or not 0.<beta<1.:
        raise ValueError("invalid error probability")
    a = np.asarray(arrivals,dtype=float)
    if a.ndim!=1 or not len(a) or (a<0).any() or not np.isfinite(a).all():
        raise ValueError("need nonnegative arrival intensities")
    i,j,k = (integer(t,"visit",0,len(a)-1) for t in dates)
    if not i<j<k:
        raise ValueError("visits must be strictly increasing")
    u = -expm1(log(beta)/n)
    if k-i>m:
        return Short(u,1.,None)
    l = min(m,j+1)
    g = np.cumsum(a[j::-1][:l])
    if not g[-1]>0 or not np.isfinite(g[-1]):
        return Short(u,1.,None)
    # Only t<k-i can contribute. Index the arrivals backward from j.
    t = np.arange(1,k-i)
    lo = np.maximum(0,t-(k-j))
    hi = np.minimum(t,j-i)
    # Positive sliding sums for F, the arrivals with j-v < t <= k-v
    # and i<v<=j. Direct sums avoid subtracting large prefixes.
    f = np.array([a[j-b+1:j-y+1].sum() if b>y else 0.
                  for y,b in zip(lo,hi,strict=True)])
    denominator = u*g[np.minimum(t,l)-1]+(1.-u)*g[-1]
    values = u*f/denominator
    peak = np.argmax(values)
    return Short(u,float(values[peak]),int(t[peak]))


def pair_point(counts,tol=1.e-13):
    """Raw pair estimate assuming zero short spells, plus derived survival."""
    a = _counts(counts)
    if tol<0 or not isfinite(tol):
        raise ValueError("invalid tolerance")
    u = np.arange(8)
    incl = (u[:,None]&u[None,:])==u[None,:]
    p = (a@incl[:,1:7].astype(np.int64))/a.sum(axis=-1,keepdims=True)
    x,y,xy,z,xz,yz = np.moveaxis(p,-1,0)
    positive = (1.-x-y+xy>tol)&(1.-x-z+xz>tol)&(1.-y-z+yz>tol)&(y>tol)
    with np.errstate(divide="ignore",invalid="ignore"):
        hxy = np.log1p((xy-x*y)/((1.-x)*(1.-y)))
        hxz = np.log1p((xz-x*z)/((1.-x)*(1.-z)))
        hyz = np.log1p((yz-y*z)/((1.-y)*(1.-z)))
        q = np.where(positive,(hxy+hyz-hxz)/(-np.log1p(-y)),np.nan)
        s = np.where(positive&(x>tol)&(q>tol),hxz/(q*(-np.log1p(-x))),np.nan)
    return q,s


def pair_confidence(counts,delta=0.,alpha=.05):
    """Use only the six marginal success counts. Assumes positive C13."""
    d = probability(delta)
    a = _counts(counts)
    if not isfinite(alpha) or not 1.e-10<=alpha<1.:
        raise ValueError("unsupported error probability")
    u = np.arange(8)
    j = u[None,[1,2,4,3,5,6]]
    k = a@((u[:,None]&j)==j).astype(np.int64)
    lo,hi = _clopper(k,a.sum(axis=-1,keepdims=True),alpha/6.)
    i,j = [0,0,1],[1,2,2]
    c0 = np.maximum(0.,lo[...,3:]-hi[...,i]*hi[...,j])
    c1 = hi[...,3:]-lo[...,i]*lo[...,j]
    fail = np.any(c1<0,axis=-1)
    a0,b0,c0 = np.moveaxis(np.log1p(_ratio(c0,(1.-lo[...,i])*(1.-lo[...,j]),0.)),-1,0)
    a1,b1,c1 = np.moveaxis(np.log1p(_ratio(np.maximum(0.,c1),
                                 (1.-hi[...,i])*(1.-hi[...,j]),np.inf)),-1,0)
    with np.errstate(divide="ignore"):
        x0,y0 = np.moveaxis(-np.log1p(-lo[...,:2]),-1,0)
        x1,y1 = np.moveaxis(-np.log1p(-hi[...,:2]),-1,0)
    qlo = _ratio(np.maximum(0.,a0+c0-b1),y1,0.)
    qhi = np.minimum(1.,_ratio(a1+c1-b0,(1.-d)*y0,np.inf))
    # Any row with a nonpositive upper recovery will be rejected.
    slo = _ratio(b0,np.where(qhi>0,qhi,1.)*x1,0.)
    shi = np.minimum(1.,_ratio(b1,qlo*x0,np.inf))
    return Bounds(qlo,qhi,slo,shi,
                  fail|(qlo>qhi)|(qhi<=0)|(slo>shi)|(b1<=0)|(a1+c1-b0<=0))


def intersection(*bounds):
    if not bounds:
        raise ValueError("at least one interval required")
    qlo = np.maximum.reduce([b.qlo for b in bounds])
    qhi = np.minimum.reduce([b.qhi for b in bounds])
    slo = np.maximum.reduce([b.slo for b in bounds])
    shi = np.minimum.reduce([b.shi for b in bounds])
    fail = np.logical_or.reduce([b.reject for b in bounds])
    return Bounds(qlo,qhi,slo,shi,fail|(qlo>qhi)|(slo>shi))
