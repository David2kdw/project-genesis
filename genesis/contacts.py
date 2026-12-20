"""Poisson replacement bath with time in units of the common relaxation time."""
from __future__ import annotations

from itertools import product
from math import exp,fsum,isfinite,log

import numpy as np
from scipy.special import logsumexp

from .reserve import distribution,certainty,tilt
from .thermal import action


def contacts(waits):
    t=np.asarray(waits,dtype=float)
    if t.ndim!=1 or not len(t) or np.isnan(t).any() or (t<0).any():
        raise ValueError("one nonnegative dwell time per contact, infinity for full reset")
    return -np.expm1(-t)


def timing(waits):
    """Return the harmonic reference arc coordinates and effective steps K."""
    r=contacts(waits)
    b=np.r_[1.,r/(2-r),1.]
    k=1+b[1:-1].sum()
    grid=np.r_[0.,np.cumsum((b[1:]+b[:-1])/(2*k))]
    grid[-1]=1.
    return grid,float(k)


def graph(waits):
    """w_ij = probability of a visit from i directly to j, i<j."""
    r=np.r_[1.,contacts(waits),1.]
    n=len(r)
    w=np.zeros((n,n))
    for i in range(n-1):
        w[i,i+1:]=r[i]*r[i+1:]*np.r_[1.,np.cumprod(1-r[i+1:-1])]
    return w


def reference(source,waits,z=0.,*,adjusted=True):
    """Interior samples of the shortest Fisher arc, with or without boundary jumps."""
    if z<0 or not isfinite(z):
        raise ValueError("invalid risk parameter")
    a=tilt(source,1/(1+z))
    b=np.full_like(a,1/len(a))
    grid,k=timing(waits)
    t=(grid if adjusted else np.linspace(0,1,len(grid)))[1:-1,None]
    angle=2*np.arcsin(.5*np.linalg.norm(np.sqrt(a)-np.sqrt(b)))
    if angle<1.e-13:
        return (1-t)*a+t*b
    y=np.sin((1-t)*angle)*np.sqrt(a)+np.sin(t*angle)*np.sqrt(b)
    return (y*y)/(y*y).sum(axis=1,keepdims=True)


def _prepare(source,levels,waits,z):
    p=distribution(source)
    r=contacts(waits)
    x=np.asarray(levels,dtype=float)
    if (x.shape!=(len(r),len(p)) or not np.isfinite(x).all() or (x<=0).any()
            or np.max(abs(x.sum(axis=1)-1))>1.e-11 or z<0 or not isfinite(z)):
        raise ValueError("each wait requires a valid positive law on the source alphabet")
    return p,x,r


def transfer(source,levels,waits,z=0.):
    """Direct propagation of the tilted microstate law through every contact."""
    p,x,r=_prepare(source,levels,waits,z)
    # At nonzero risk p evolves under sequential exponential reweighting.
    # At zero risk only the ordinary microstate distribution is required.
    angle=np.log(len(p)*x)
    differences=np.diff(angle,axis=0,prepend=np.zeros_like(angle[:1]),
                        append=np.zeros_like(angle[:1]))
    out=[]
    for j,delta in enumerate(differences):
        v=certainty(delta,p,z)
        out.append(v)
        if j<len(r):
            if z:
                y=-z*(delta-v)
                if np.max(y)>600:
                    logs=np.log(p)+y
                    p=np.exp(logs-logsumexp(logs))
                else:
                    p=p*np.exp(y)
                    p=p/p.sum()
            p=(1-r[j])*p+r[j]*x[j]
    return fsum(out)


def subset_loss(source,levels,waits,z=0.):
    """Exact enumeration of Bernoulli subsets, for small schedules only."""
    p,x,r=_prepare(source,levels,waits,z)
    if len(r)>16:
        raise ValueError("too many subsets, use the transfer computation")
    start=tilt(p,1/(1+z))
    end=np.full_like(p,1/len(p))
    costs=[]
    weights=[]
    for active in product((False,True),repeat=len(r)):
        mask=np.array(active)
        prob=float(np.prod(np.where(mask,r,1-r)))
        if prob:
            path=np.vstack((start,x[mask],end))
            costs.append(action(path,z)[0])
            weights.append(prob)
    return -certainty(-np.array(costs),np.array(weights),z)


def geometric_set(source,levels,waits,z=0.):
    """Mean visited Rényi action, its quadratic lower bound and scalar effective K."""
    p,x,r=_prepare(source,levels,waits,z)
    start=tilt(p,1/(1+z))
    path=np.vstack((start,x,np.full_like(p,1/len(p))))
    w=graph(waits)
    i,j=np.nonzero(w)
    f,g=path[i],path[j]
    logratio=np.log(f)-np.log(g)
    if z:
        cost=np.log1p((f*np.expm1(z*logratio)).sum(axis=1))/z
    else:
        cost=(f*logratio).sum(axis=1)
    angle=2*np.arcsin(.5*np.linalg.norm(np.sqrt(start)-np.sqrt(path[-1])))
    _,k=timing(waits)
    return float(w[i,j]@cost),angle**2/k,k
