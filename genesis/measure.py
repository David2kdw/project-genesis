"""Observation-only comparisons on uninterrupted histories without reseeding."""
from __future__ import annotations

import numpy as np

from .finite import integer

LABELS=("P","M","B","H","D","PM","PMBD")


def trailing(a: np.ndarray, window: int) -> np.ndarray:
    """Time by world arrays. Return zero before the first *complete* window."""
    n=integer(window,"window")
    x=np.asarray(a,dtype=float)
    out=np.zeros_like(x)
    if n>len(x):
        return out
    if n==1:
        return x.copy()
    sums=np.concatenate((np.zeros_like(x[:1]),np.cumsum(x,axis=0)))
    out[n-1:]=(sums[n:]-sums[:-n])/n
    return out


def windows(data: dict, width: int):
    summaries={k:trailing(data[k],width) for k in
               ("cue_gain","record_effect","record_gain","deep_effect")}
    usable=(data["next_n"]>0)&(trailing(data["n"]>0,width)>=1.)
    return summaries,usable


def classify(summary: dict, usable: np.ndarray, thresholds: dict, factor: float=1.):
    """Labels depend on action effects and have no role in transitions."""
    if not np.isfinite(factor) or factor<=0:
        raise ValueError("threshold multiplier must be positive")
    def above(k,sign=1.):
        return sign*summary[k]>=factor*thresholds[k]-1e-12
    p=usable & above("cue_gain")
    m=usable & above("record_effect")
    b=m & above("record_gain")
    h=m & above("record_gain",-1.)
    d=usable & above("deep_effect")
    return dict(P=p,M=m,B=b,H=h,D=d,PM=p&m,PMBD=p&m&b&d)


def history(flags,active):
    """First is one-based. Zero means unobserved by the endpoint."""
    held=np.maximum.accumulate(flags,axis=0)
    loss=held & ~flags
    lost=np.maximum.accumulate(loss,axis=0)
    return dict(ever=held[-1],end=flags[-1],
                first=np.where(held[-1],flags.argmax(axis=0)+1,0),
                any_loss=lost[-1],loss_active=(loss & active).any(axis=0),
                recovered=(flags & lost).any(axis=0),fraction=flags.mean(axis=0))


def ordering(p,m):
    return dict(neither=(p==0)&(m==0),only_p=(p>0)&(m==0),only_m=(p==0)&(m>0),
                p_first=(m>p)&(p>0),m_first=(p>m)&(m>0),same=(p==m)&(m>0))
