"""Mean absorption without recovering tiny exit probabilities by subtraction."""
from __future__ import annotations

import numpy as np

from .finite import integer, Renewal


def mean_time(transition: Renewal, *, block: int = 64, overwrite: bool = False,
              band: int | None = None):
    """Solve m = 1 + T m for a proper finite discrete chain.

    The probability of entering the loss state MUST be provided explicitly.
    Positive stochastic elimination replaces 1-T_ii by the sum of remaining
    exit flows, even when the diagonal rounds to 1. Treats each input row
    as normalized up to floating point roundoff. Rows without a path to loss
    eventually cause a zero pivot. In overwrite mode the arrays are consumed.
    An optional verified half-bandwidth skips known zeros. Elimination in
    natural order never creates a nonzero outside the original band.
    """
    step=integer(block,"panel size")
    p=transition.active
    d=transition.death
    if not overwrite:
        p=np.array(p,dtype=float,copy=True,order="C")
        d=np.array(d,dtype=float,copy=True)
    if (p.dtype!=np.float64 or d.dtype!=np.float64 or p.ndim!=2 or p.shape[0]!=p.shape[1]
            or p.shape[0]<1 or d.shape!=(p.shape[0],)):
        raise ValueError("a nonempty double precision kernel is required")
    n=len(d)
    if not np.isfinite(p).all() or not np.isfinite(d).all() or min(p.min(),d.min())<0:
        raise ValueError("invalid transition probabilities")
    if np.max(np.abs(p.sum(axis=1)+d-1))>1.e-10:
        raise ValueError("active and absorbing probabilities must sum to one")
    width=n if band is None else integer(band,"half-bandwidth",0)
    if width<n-1:
        for i in range(n-width-1):
            if np.any(p[i,i+width+1:]) or np.any(p[i+width+1:,i]):
                raise ValueError("specified band omits nonzero flows")
    rhs=np.ones(n)
    for start in range(0,n,step):
        end=min(start+step,n)
        stop=min(n,end+width)
        local,absorbed,cost=p[:stop,:stop],d[:stop],rhs[:stop]
        # Defer the large trailing update to a dense matrix product.
        for i in range(start,end):
            out=absorbed[i]+local[i,i+1:].sum()
            if out<=0.:
                raise ArithmeticError("unresolved probability of loss or nonabsorbing class")
            cost[i]/=out
            absorbed[i]/=out
            local[i,i+1:]/=out
            cost[i+1:]+=local[i+1:,i]*cost[i]
            absorbed[i+1:]+=local[i+1:,i]*absorbed[i]
            # Eliminate from the remaining rows of this panel and the columns
            # that supply their future incoming flows, exactly once.
            if i+1<end:
                local[i+1:end,i+1:]+=local[i+1:end,i,None]*local[i,None,i+1:]
                local[end:,i+1:end]+=local[end:,i,None]*local[i,None,i+1:end]
        for j in range(end,stop,max(step,256)):
            local[j:j+max(step,256),end:]+=local[j:j+max(step,256),start:end]@local[start:end,end:]
    for i in range(n-2,-1,-1):
        rhs[i]+=p[i,i+1:]@rhs[i+1:]
    if not np.isfinite(rhs).all() or rhs.min()<1.-1.e-10:
        raise ArithmeticError("unresolved mean lifetime")
    return rhs
