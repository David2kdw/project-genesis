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


def transform(z,lam,R,mesh):
    """Numerical passage transforms from the entrance and from zero.

    Solve the nearest-neighbor hitting recursion for complex Laplace inputs.
    Leading deterministic tail correction only, at each omitted outer segment.
    """
    s = np.asarray(z,dtype=complex)
    dx = 1./mesh
    m = mesh*R
    x = np.arange(m,-m,-1,dtype=float)*dx
    v = 2.*dx*(lam-x*x)
    down = np.full_like(x,.5/dx**2)
    keep = v!=0
    down[keep] *= v[keep]/np.expm1(v[keep])
    up = down*np.exp(v)
    up[0] = 0.
    deficit = np.zeros_like(s)
    product = np.ones_like(s)
    for i,(l,r) in enumerate(zip(down,up)):
        if i==m:
            from_upper = product
            product = np.ones_like(s)
        h = (s+r*deficit)/l
        deficit = h/(1.+h)
        product /= 1.+h
    tail = 1./R+lam/(3.*R**3)+lam**2/(5.*R**5)
    both = np.exp(-tail*s)
    return product*from_upper*both**2,product*both


def cdf(lam,t,*,R=40,mesh=240,period=32.,shift=.75,terms=512):
    """Discount, periodize and invert F(t), not a sample of paths.

    Gives (high-start CDF, center-start CDF, per-start empirical series tails).
    The last array is the absolute contribution envelope from the upper half
    of frequencies included. It is not a bound on the omitted series.
    """
    t = np.asarray(t,dtype=float)
    if (t.ndim!=1 or np.any(t<=0.) or np.any(t>=period) or not np.isfinite(t).all()
        or R<8 or mesh<20 or shift<=0 or terms<16 or not -4.<=lam<=1.):
        raise ValueError("invalid inversion domain")
    z = shift+2j*np.pi*np.arange(terms+1)/period
    val = np.array(transform(z,lam,R,mesh))/z/period
    val[:,1:] *= 2.
    exp_window = np.exp(np.outer(z,t))
    x = (val@exp_window).real
    tail = abs(val[:,1+terms//2:])@abs(exp_window[1+terms//2:])
    return x[0],x[1],tail
