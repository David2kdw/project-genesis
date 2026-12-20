"""Small, correlated date posteriors for checking both stages of the D2i converse."""
from __future__ import annotations

from itertools import product

import numpy as np
from scipy.special import xlogy

from .common import table
from .rare import OUT


def product_law(n,p):
    states = np.array(list(product((0.,1.),repeat=n)))
    return states,np.prod(np.where(states,p,1-p),axis=1)


def relative(q,v):
    return np.sum(xlogy(q,q/v))


def direct(q,x,c):
    return q @ ((1+c)**(x @ x.T)) @ q


def spectral(q,n,p,c):
    """Coefficients of the product likelihood kernel in its orthogonal basis."""
    pi = np.array([1-p,p])
    root = np.sqrt(pi)
    w,r = np.linalg.eigh((root[:,None]*root)*np.array([[1.,1.],[1.,1.+c]]))
    phi = r[:,::-1]/root[:,None]
    values = w[::-1]
    basis = np.ones((1,1))
    spectrum = np.ones(1)
    for _ in range(n):
        basis = np.kron(basis,phi)
        spectrum = np.kron(spectrum,values)
    degree = np.array([j.bit_count() for j in range(len(q))])
    coef = (q @ basis)**2*spectrum
    return np.bincount(degree,weights=coef,minlength=n+1)


def tree(q,x,p,a):
    """Return expected inspected entropy, remaining entropy, fresh count and visits."""
    u = q @ x
    options = np.flatnonzero(u>a)
    if len(options)==0:
        ref = np.prod(np.where(x,p,1-p),axis=1)
        return np.array([0.,relative(q,ref),0.,0.])
    i = options[0]
    pk = float(np.clip(u[i],0.,1.))
    out = np.array([relative(np.array([1-pk,pk]),np.array([1-p,p])),0.,pk,1.])
    for z in (0,1):
        mask = x[:,i]==z
        wt = q[mask].sum()
        if wt>0:
            out += wt*tree(q[mask]/wt,np.delete(x[mask],i,axis=1),p,a)
    return out


def examples():
    rng = np.random.default_rng(63128000)
    for n in (4,7,9):
        x,prior = product_law(n,.125)
        total = x.sum(axis=1)
        for kind,v in (("product",prior),("all_together",np.where(total==0,.875,
                           np.where(total==n,.125,0.))),
                       ("exact_two",1.*(total==2)),
                       ("same_parity",prior*(total%2==0)),
                       ("first_implies_second",prior*(x[:,0]==x[:,1])*(1+30*x[:,0])),
                       ("random",rng.gamma(.3,size=len(total)))):
            q = v/v.sum()
            p = .125
            original = relative(q,prior)
            for c in (.1,1.,3.):
                marg = q @ x
                moment = direct(q,x,c)
                levels = spectral(q,n,p,c)
                independent = np.prod(1+c*marg**2)
                for a in (.1,.3,.8):
                    inspected,residual,count,visits = tree(q,x,p,a)
                    yield dict(n=n,p=p,law=kind,c=c,threshold=a,entropy=original,
                        inspected=inspected,residual=residual,chain_error=abs(inspected+residual-original),
                        visits=visits,confirmed=count,
                        initial_only=marg[marg>a].sum(),moment=moment,
                        products_of_marginals=independent,spectral=levels.sum(),
                        relative_error=abs(levels.sum()/moment-1),
                        high_degree_fraction=levels[3:].sum()/moment)


if __name__=="__main__":
    table(OUT/"kernel.csv",examples())
