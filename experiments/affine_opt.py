"""Candidate generator for I4m. Floating results are not the certificates.

The latent support is discretized, high counts are coarsened, and a smooth
dual problem is solved in floating point. A separate verifier treats the
answers as arbitrary proposals, including under optimizer failure.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import sqrt

import numpy as np
from scipy.special import bdtrc, gammaln, xlogy, xlog1py

GRID = 10**12


@dataclass
class Grid:
    nodes: np.ndarray
    matrix: np.ndarray
    f: np.ndarray
    n: int


def domain(e,m,n,width=48,density=24,edge=None):
    length = min(width,m)
    # Finer near the low-rate edge where small changes in the likelihood
    # matter to the approximation. Combine a final class of counts.
    stop = min(m,max(e*m+2*length+32,128))
    if edge is not None:
        stop = min(m,edge)
        if stop<=m*e:
            raise ValueError("empty interval")
    theta = np.linspace(0.,np.pi,int(density*sqrt(stop))+24)
    u = e+(stop/m-e)*(np.sin(theta/2)**2)
    nodes = np.unique(np.rint((np.r_[0.,u,1.] if edge is None else np.r_[0.,u])*GRID).astype(np.int64))
    val = nodes[:,None]/GRID
    j = np.arange(length)
    mat = np.exp(gammaln(m+1)-gammaln(j+1)-gammaln(m-j+1)
                 +xlogy(j,val)+xlog1py(m-j,-val))
    mat = np.column_stack([mat, bdtrc(length-1,m,val[:,0])])
    mat /= mat.sum(axis=1)[:,None]
    f = np.zeros(len(nodes))
    f[0] = 1.
    return Grid(nodes,mat,f,n)


@dataclass
class Fit:
    a: float
    g: np.ndarray
    weights: np.ndarray
    residual: np.ndarray
    risk: np.ndarray
    value: float
    factor: np.ndarray  # Hessian = -2 * factor @ factor.T (log weights scaled)


def fit(grid,w):
    """Maximize min weighted risk by varying positive weights.

    In solving for the minimizing score use the centered design, divided
    by the square root of each column's marginal mass. Its Gram matrix has
    eigenvalues <=1 before adding I/n. QR avoids squaring the conditioning.
    """
    n,F,y = grid.n, grid.matrix, grid.f
    p = w@F
    root = np.sqrt(p)
    a = float(w@y)
    col = (F-p)/root
    m = F.shape[1]
    s = np.sqrt(w)
    X = np.vstack([col*s[:,None],np.eye(m)/sqrt(n)])
    Y = np.r_[s*(y-a),np.zeros(m)]
    Q,R = np.linalg.qr(X, mode="reduced")
    g = np.linalg.solve(R,Q.T@Y)/root
    r = y-a-F@g
    risk = r*r + F@(g*g)/n
    # For the Hessian of the minimized criterion over the weights, use
    # the same fixed coordinate transform (intercept centered by p).
    A = (F*(g/(n*root)) - r[:,None]*col)*w[:,None]
    U = np.column_stack([r*w, np.linalg.solve(R.T,A.T).T])
    return Fit(a,g,w,r,risk,float(w@risk),U)


def step(q,mu):
    # Newton in the relative weights, with a log barrier for positivity.
    w = q.weights
    U = q.factor
    d = U.shape[1]
    mat = U.T@U + (.5*mu)*np.eye(d)
    rhs = np.column_stack((w*(q.risk-q.value)+mu,w))
    y = (rhs-U@np.linalg.solve(mat,U.T@rhs))/mu
    dz = y[:,0]-y[:,1]*((w@y[:,0])/(w@y[:,1]))
    if not np.all(np.isfinite(dz)):
        raise ArithmeticError("nonfinite update")
    gain = float(rhs[:,0]@dz)
    return dz,gain


def propose(grid,tolerance=.00025,max_steps=180,debug=False):
    w = np.ones(grid.f.size)
    w[0] = len(w)-1
    w/=w.sum()
    q = fit(grid,w)
    count = 0
    mu = q.value/len(w)
    for count in range(max_steps):
        if q.risk.max() <= (1+tolerance)*q.value:
            break
        dz,gain = step(q,mu)
        if debug and count%10==0:
            print(count,round(q.risk.max()/q.value,5),q.value,mu*len(w)/q.value,gain/mu)
        if gain<.1*mu:
            mu *= .25
            continue
        t = min(1.,-.98/min(-1.e-300,float(dz.min())))
        for _ in range(45):
            v = w*(1.+t*dz)
            v /= v.sum()
            alt = fit(grid,v)
            diff = alt.value-q.value+mu*np.log(v/w).sum()
            if diff>.03*t*gain:
                w,q = v,alt
                break
            t *= .5
        else:
            break
    return q,count
