"""Vectorized deterministic cross-only comparisons in the H3 parameter setting."""
from __future__ import annotations

import numpy as np

from genesis.traffic import rates
from .diversity_sample import design

A,B = rates(design()["rule"])
CODES = ("pending","empty","too_few","below","above")
TOL = 1.e-9


def with_equal_shares(v,which):
    """Apply equal shares over current labels to both or just one layer."""
    if which not in ("unaltered","current","previous","both"):
        raise ValueError("unknown equalization")
    x,w = v[:,0],v[:,1]
    nz = x>0
    d = nz/np.maximum(1,nz.sum(1,keepdims=True))
    def equal(y):
        return np.where(nz.any(1,keepdims=True),d*y.sum(axis=1,keepdims=True),y)
    new = equal(x) if which in ("current","both") else x
    old = equal(w) if which in ("previous","both") else w
    return np.stack([new,old],1)


def share(x,n):
    return np.divide(x,n[:,None],out=np.zeros_like(x),where=n[:,None]>0.)


def check(x,w):
    """Numerical basin tests, sufficient conditions only for the positive case."""
    n,m = x.sum(1),w.sum(1)
    p,q = share(x,n),share(w,m)
    e = 1.-(p*q).sum(1)
    G = 1.-(p*p).sum(1)-.5*np.abs(p-q).sum(1)**2
    z = np.minimum(np.minimum(n,m),.256)
    margin = -np.expm1(-z*(A+B*z*np.minimum(e,G)))-z
    h = np.select([n==0.,(x>0).sum(1)<=12,np.maximum(n,m)<=.13,margin>TOL],
                  [1,2,3,4],default=0)
    return h,margin,e,G


def step(x,w):
    z = x*(A+B*(w.sum(1,keepdims=True)-w))
    u = z.sum(1,keepdims=True)
    return z*np.divide(-np.expm1(-u),u,out=np.ones_like(u),where=u>0.)


def follow(v,times,limit=4096):
    """State axis order is history, current/previous, label. Measures per site.

    Check the state on the first 1024 dates or until all are classified,
    then continue just the unclassified states up to the limit if necessary.
    Return recorded snapshots at all supplied dates even after classification.
    These comparisons use double precision. A positive status is not a promise
    of finite survival. Small floating point margins need a separate check.
    """
    a = np.asarray(v,dtype=float)
    if (a.ndim!=3 or a.shape[1]!=2 or not np.isfinite(a).all() or (a<0.).any()
        or np.any(a.sum(2)>1.+1.e-12) or np.any((a[:,0]>0)&(a[:,1]==0)) or
        not len(times) or min(times)<0 or max(times)>limit):
        raise ValueError("invalid initial state or dates")
    x,w = a[:,0],a[:,1]
    results = {}
    category = np.zeros(len(x),dtype=np.int8)
    date = np.full(len(x),-1,dtype=np.int32)
    first_margin = np.zeros(len(x))
    for t in range(max(times)+1):
        unknown = np.flatnonzero(category==0)
        if len(unknown):
            h,m,e,G = check(x[unknown],w[unknown])
            resolved = unknown[h>0]
            category[resolved] = h[h>0]
            date[resolved] = t
            first_margin[resolved] = m[h>0]
        if t in times:
            h,m,e,G = check(x,w)
            results[t] = np.stack([x.sum(1),e,G],-1)
        x,w = step(x,w),x
    unknown = np.flatnonzero(category==0)
    for t in range(max(times)+1,limit+1):
        if not len(unknown):
            break
        h,m,e,G = check(x[unknown],w[unknown])
        resolved = unknown[h>0]
        category[resolved] = h[h>0]
        date[resolved] = t
        first_margin[resolved] = m[h>0]
        unknown = unknown[h==0]
        if len(unknown):
            x[unknown],w[unknown] = step(x[unknown],w[unknown]),x[unknown]
    return np.stack([results[t] for t in times],1),category,date,first_margin
