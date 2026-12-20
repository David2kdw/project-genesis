"""Independent scalar check by a nearest-neighbor continuous-time chain.

The lower endpoint is absorbing and the upper endpoint is reflecting.
No use of the Riccati solver to supply boundary data.
"""
from __future__ import annotations


import numpy as np

from genesis.passage_law import Law


def check(lam,R=40,mesh=200,rates=(.1,.5)):
    """Return laws from +R and 0 with both truncation tails estimated separately."""
    dx = 1./mesh
    m = mesh*R
    x = np.arange(m,-m,-1,dtype=float)*dx
    mu = lam-x*x
    z = 2.*dx*mu
    # Exponential fitting. Up minus down gives the drift divided by dx.
    down = np.full_like(x,.5/dx**2)
    keep = (z!=0)
    down[keep] *= z[keep]/np.expm1(z[keep])
    up = down*np.exp(z)
    up[0] = 0.
    s = np.array(rates)
    deficit = np.zeros_like(s)
    moments = np.zeros(2+len(s))
    u,v = 0.,0.
    results = []
    tail = 1./R+lam/(3.*R**3)+lam**2/(5.*R**5)
    for i,(l,r) in enumerate(zip(down,up)):
        if i==m:
            results.append(moments.copy())
        new = (1.+r*u)/l
        v = new*new+r/l*(v+u*u)
        u = new
        value = (s+r*deficit)/l
        deficit = value/(1.+value)
        moments[0] += u
        moments[1] += v
        moments[2:] += np.log1p(value)
    def law(v,ends):
        return Law(v[0]+ends*tail,v[1],tuple(np.exp(-v[2:]-ends*s*tail)))
    return law(moments,2),law(moments-results[0],1)
