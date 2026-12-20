"""Permutation reduction for one mark per independently revisited context."""
from __future__ import annotations

import numpy as np

from .finite import Renewal,integer


def aggregate(kernel: Renewal,contexts: int):
    """Group specified counts by number of bad registers in a full bank.

    Each step visits a uniformly drawn context and only changes its register.
    Input order all G counts then all B counts. Output in order of bad count.
    """
    count=integer(contexts,"contexts")
    k=len(kernel.death)//2
    if kernel.active.shape!=(2*k,2*k) or k<1 or kernel.death.shape!=(2*k,):
        raise ValueError("need two single-sign count blocks")
    m=k*(count+1)
    if m>10000:
        raise ValueError("count enumeration too large, use samples")
    source=kernel.active.reshape(2,k,2,k)
    death=kernel.death.reshape(2,k)
    matrix=np.zeros((m,m))
    target=matrix.reshape(count+1,k,count+1,k)
    loss=np.empty((count+1,k))
    for b in range(count+1):
        bad=b/count
        good=1.-bad
        loss[b]=good*death[0]+bad*death[1]
        target[b,:,b,:]=good*source[0,:,0,:]+bad*source[1,:,1,:]
        if b:
            target[b,:,b-1,:]=bad*source[1,:,0,:]
        if b<count:
            target[b,:,b+1,:]=good*source[0,:,1,:]
    err=float(abs(matrix.sum(axis=1)+loss.ravel()-1).max())
    return Renewal(matrix,loss.ravel(),err)


def independent_sign(kernel: Renewal, v: float):
    """Fresh common sign each step. No intervention on individual errors."""
    if not 0<=v<=1:
        raise ValueError("invalid fresh sign accuracy")
    k=len(kernel.death)//2
    weights=np.array([v,1-v])
    active=kernel.active.reshape(2,k,2,k).sum(axis=2)
    m=np.einsum("i,ijk->jk",weights,active)
    d=weights@kernel.death.reshape(2,k)
    return Renewal(m,d,float(abs(m.sum(axis=1)+d-1.).max()))


def moment_matrix(p,y,s,contexts):
    """Count-grouped tilted matrix, row order by ascending number of bad signs."""
    p=np.asarray(p,dtype=float)
    y=np.asarray(y,dtype=float)
    a=y[:,None]**(-s)*p
    c=integer(contexts,"contexts",1,512)
    z=np.arange(c+1)/c
    return (np.diag((1-z)*a[0,0]+z*a[1,1])
            +np.diag((1-z[:-1])*a[0,1],1)+np.diag(z[1:]*a[1,0],-1))
