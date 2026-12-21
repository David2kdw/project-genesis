"""Calendar design with a finite age distribution and propagation delays."""
from __future__ import annotations

import numpy as np

from .intervals import difference,matrices


def spans(visits,arrivals,survival):
    """Mean staying through i and j, for i<=j on a sorted integer calendar.

    arrivals[t] is mean eligibility starts at t including any travel delay.
    survival[k] is survival *past* age k. Both arrays must start at zero (date
    and age indices) with support of observations through the last visit.
    """
    v = np.asarray(visits)
    a = np.asarray(arrivals,float)
    s = np.asarray(survival,float)
    if (v.ndim!=1 or not len(v) or v.dtype.kind not in "iu" or v[0]<0
            or np.any(v[1:]<=v[:-1]) or a.ndim!=1 or s.ndim!=1
            or v[-1]>=min(len(a),len(s)) or not np.isfinite(a).all()
            or not np.isfinite(s).all() or (a<0).any() or s[0]>1.
            or s[-1]<0. or np.any(np.diff(s)>0.)):
        raise ValueError("invalid or incomplete calendar inputs")
    v = v.astype(np.int64)
    out = np.zeros((len(v),len(v)))
    for j,d in enumerate(v):
        out[:j+1,j] = (a[:d+1]*s[d::-1]).cumsum()[v[:j+1]]
    return out


def select(c,triples):
    """Subselect coverage, then difference on the new calendar."""
    x = np.asarray(c,float)
    t = np.asarray(triples)
    if (x.ndim!=2 or x.shape[0]!=x.shape[1] or not np.isfinite(x).all() or (x<0).any()
            or t.ndim!=2 or t.shape[1]!=3 or t.dtype.kind not in "iu" or (t<0).any()
            or (t>=len(x)).any() or np.any(t[:,1:]<=t[:,:-1])):
        raise ValueError("invalid triple or coverage matrix")
    return x[t[:,:,None],t[:,None,:]]


def spells(c):
    """Remove only small negative roundoff after differencing."""
    a = difference(c)
    if np.any(a < -1.e-12*max(1.,np.max(c))):
        raise ValueError("coverage incompatible with intervals")
    return np.maximum(a,0.)


def metrics(c,q):
    """Vectorized three-visit search using log-void covariances (§7).

    Input shape (candidate,3,3). No survival extrapolation. Caller must ensure
    interval-compatible intensities and avoid extreme saturation or cancellation.
    """
    if (not np.isfinite(q) or not 0<q<=1. or c.ndim!=3 or c.shape[1:]!=(3,3)
            or (c[:,0,2]<=0).any() or not np.isfinite(c).all() or (c<0).any()):
        raise ValueError("positive spanning intensity and recovery required")
    h = np.zeros((len(c),8))
    h[:,[1,2,4]] = q*np.diagonal(c,axis1=-2,axis2=-1)
    h[:,[3,5,6]] = q*q*c[:,[0,0,1],[1,2,2]]
    h[:,7] = q*h[:,5]
    alt = matrices(3)[1]
    b = h@alt
    k = np.arange(8)
    cov = np.expm1(b[:,:,None]+b[:,None,:]-b[:,k[:,None]|k[None,:]])
    survival = h[:,5]/(q*h[:,1])
    dq = (alt[:,7]-q*alt[:,5])/h[:,[5]]
    ds = survival[:,None]*(2*alt[:,5]/h[:,[5]]-alt[:,7]/h[:,[7]]-alt[:,1]/h[:,[1]])

    def var(x):
        return np.einsum("ni,nij,nj->n",x,cov,x)

    vq,vs = var(dq),var(ds)
    if not np.isfinite(vq+vs).all() or (vq<=0.).any() or (vs<0.).any():
        raise ArithmeticError("unstable variance or degenerate triple")
    return dict(chance=-np.expm1(-b[:,7]),qvar=vq,s=survival,svar=vs,
                overlap=c[:,0,2],void=b[:,7])
