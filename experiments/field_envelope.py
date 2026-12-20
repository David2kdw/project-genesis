"""I3. Candidate tangent points for unrestricted binomial-mixture likelihoods.

No optimization result need be trusted for the upper bound. Any strictly
positive vector of the right length gives a global tangent. The better the
fit, the tighter the bound. See field_bounds for interval verification.
"""
from __future__ import annotations

from math import comb

import numpy as np
from scipy.optimize import minimize

from .common import table
from .field_fit import OUT, read_data


def basis(m, t):
    t = np.asarray(t)[:,None]
    k = np.arange(m+1)
    return (np.array([comb(m,i) for i in range(m+1)]) * t**k * (1.-t)**(m-k))


def mixture_objective(z, y):
    m = len(y)-1
    w, t = np.split(z,2)
    M = basis(m,t)
    short = np.pad(basis(m-1,t), [(0,0),(1,1)])
    dM = m*(short[:,:-1]-short[:,1:])
    p = (w@M).clip(min=1.e-200)
    score = y/p
    return -y@np.log(p), -np.r_[M@score, w*(dM@score)]


def fit_mixture(y):
    """Optimize a finite trial mixture with free nodes and weights."""
    m = len(y)-1
    y = y/y.sum()
    attempts = []
    for bins in (4, m//2+2, m+1):
        for offset in (0.,.27):
            z = np.r_[np.ones(bins)/bins,np.linspace(0.,1.-offset,bins)]
            constraint = dict(type="eq",fun=lambda r:r[:bins].sum()-1.,
                              jac=lambda r:np.r_[np.ones(bins),np.zeros(bins)])
            r = minimize(mixture_objective,z,args=(y,),bounds=[(0.,1.)]*len(z),
                         method="SLSQP",jac=True,constraints=(constraint,),
                         options={"maxiter":1500,"ftol":1e-14})
            w,t = np.split(r.x,2)
            p = (w@basis(m,t))/w.sum()
            if np.all(p>0):
                attempts.append((-y@np.log(p),p,r.status))
    _,p,status = min(attempts,key=lambda z:z[0])
    return p,status


def envelope():
    for name, y in read_data().items():
        p,status = fit_mixture(y)
        for k, value in enumerate(p):
            yield dict(name=name, k=k, reference=f"{value:.14g}", optimizer_status=status)


if __name__ == "__main__":
    table(OUT/"tangents.csv",envelope())
