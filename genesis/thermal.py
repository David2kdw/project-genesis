"""Optimal work with a finite number of independent equilibrium contacts.

See docs/theory/finite-work.md. Internally, a path has rows x_0,...,x_M.
Row 0 is the tilted source and row M is uniform. Rows 1 through M-1 are
actual quench settings. All temperatures and energies are dimensionless.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import isfinite

import numpy as np
from scipy.linalg import solveh_banded
from scipy.special import softmax

from .finite import integer
from .reserve import Cycle,distribution,renyi,tilt


def _distance(a,b):
    # Sphere of radius two. Chord formula avoids acos(1-eps) cancellation.
    return 4*np.arcsin(.5*np.linalg.norm(np.sqrt(a)-np.sqrt(b),axis=-1))


def fisher(a,b):
    a,b=distribution(a),distribution(b)
    if a.shape!=b.shape:
        raise ValueError("different endpoint alphabets")
    return float(_distance(a,b))


def interpolate(a,b,edges,*,mode="fisher"):
    m=integer(edges,"edges")
    a,b=distribution(a),distribution(b)
    if a.shape!=b.shape or mode not in ("fisher","linear"):
        raise ValueError("invalid path endpoints or interpolation")
    t=np.linspace(0.,1.,m+1)[:,None]
    angle=.5*_distance(a,b)
    if mode=="linear" or angle<1.e-13:
        return (1-t)*a+t*b
    arc=(np.sin((1-t)*angle)*np.sqrt(a)+np.sin(t*angle)*np.sqrt(b))/np.sin(angle)
    rows=arc**2
    return rows/rows.sum(axis=1,keepdims=True)


def _check(path,z):
    x=np.asarray(path,dtype=float)
    if (x.ndim!=2 or min(x.shape)<2 or not np.isfinite(x).all() or
            np.any(x<=0) or np.max(abs(x.sum(axis=1)-1))>1.e-11 or
            not isfinite(z) or z<0):
        raise ValueError("need a positive path of laws and nonnegative exponent")
    return x


def _edge(path,z):
    """Edge costs, escort laws, and (escort - starting law)/z continuously at zero."""
    a,b=path[:-1],path[1:]
    delta=np.log(a)-np.log(b)
    mu=np.sum(a*delta,axis=1,keepdims=True)
    v=delta-mu
    if z==0:
        return mu[:,0],a,a*v
    arg=z*v
    if np.max(arg)>480:
        logs=np.log(a)+arg
        center=logs.max(axis=1,keepdims=True)
        raw=np.exp(logs-center)
        mass=raw.sum(axis=1,keepdims=True)
        r=raw/mass
        return (mu+(np.log(mass)+center)/z)[:,0],r,(r-a)/z
    differ=np.expm1(arg)
    shift=np.sum(a*differ,axis=1,keepdims=True)
    slope=a*(differ-shift)/(z*(1+shift))
    return (mu+np.log1p(shift)/z)[:,0],a+z*slope,slope


def action(path,z=0.):
    """Directed path divergence and gradient with respect to free internal logits."""
    path=_check(path,z)
    cost,r,delta=_edge(path,z)
    grad=path[1:-1]-r[:-1]+(1+z)*delta[1:]
    return float(cost.sum()),grad[:,:-1]


def _outer(a):
    return a[:,:,None]*a[:,None,:]


def _solve(path,z,r,grad):
    """Positive block tridiagonal preconditioner. Exact Hessian at the optimum."""
    n,d=grad.shape
    projected=r[:,:-1]
    edge=(1+z)*(projected[:,:,None]*np.eye(d)-_outer(projected))
    diag=edge[:-1]+edge[1:]+_outer(path[1:-1,:-1]-projected[:-1])/(1+z)
    # Put the lower triangle and the block below it in LAPACK band order.
    ab=np.zeros((min(2*d,n*d),n*d))
    for i in range(d):
        for j in range(d):
            if i>=j:
                ab[i-j,j::d]=diag[:,i,j]
            if n>1:
                ab[d+i-j,j:-d:d]=-edge[1:-1,i,j]
    return solveh_banded(ab,-grad.ravel(),lower=True,overwrite_ab=True,
                         overwrite_b=True,check_finite=False).reshape(n,d)


@dataclass(frozen=True)
class Schedule:
    source:np.ndarray
    z:float
    path:np.ndarray
    loss:float
    work:float
    residual:float
    iterations:int

    @property
    def contacts(self):
        return len(self.path)-2

    @property
    def length(self):
        return float(_distance(self.path[0],self.path[-1]))

    @property
    def distances(self):
        return _distance(self.path[:-1],self.path[1:])

    def cycle(self,load):
        return Cycle.finite(self.source,self.path[1:-1],load)


def optimum(source,contacts,z=0.,*,initial=None,tolerance=2.e-12,maxiter=100):
    """Minimize the path loss using a damped covariance solve with Armijo descent."""
    n=integer(contacts,"number of contacts")
    kmax=integer(maxiter,"iteration limit")
    p=distribution(source)
    if not isfinite(z) or z<0 or not isfinite(tolerance) or tolerance<=0:
        raise ValueError("invalid risk parameter or tolerance")
    start=tilt(p,1/(1+z))
    u=np.full(len(p),1/len(p))
    path=interpolate(start,u,n+1)
    if initial is not None:
        v=np.asarray(initial,dtype=float)
        if v.shape!=path[1:-1].shape:
            raise ValueError("one law for each contact required")
        path[1:-1]=v
    _check(path,z)
    trial=path.copy()
    for k in range(kmax+1):
        costs,r,delta=_edge(path,z)
        loss=float(costs.sum())
        grad=(path[1:-1]-r[:-1]+(1+z)*delta[1:])[:,:-1]
        residual=float(abs(grad).max())
        if residual<=tolerance:
            path.setflags(write=False)
            p.setflags(write=False)
            return Schedule(p,float(z),path,loss,renyi(p,1/(1+z))-loss,residual,k)
        if k==kmax:
            break
        step=_solve(path,z,r,grad)
        slope=float((grad*step).sum())
        if not isfinite(slope) or slope>=0:
            raise ArithmeticError("no finite descent direction")
        logits=np.log(path[1:-1])
        update=np.pad(step,((0,0),(0,1)))
        size=min(1.,5./np.max(abs(update)))
        for _ in range(54):
            trial[1:-1]=softmax(logits+size*update,axis=1)
            if trial.min()>0:
                new=float(_edge(trial,z)[0].sum())
                if new<=loss+1.e-4*size*slope+5.e-15*max(1.,abs(loss)):
                    break
            size*=.5
        else:
            raise ArithmeticError("schedule line search failed")
        path,trial=trial,path
    raise ArithmeticError(f"failed to reach stationarity in {kmax} steps, residual {residual}")

def expansion(source,z):
    """Coefficients of M**-1 and M**-2 for the optimized path loss (M=J+1)."""
    if not np.isfinite(z) or z<0:
        raise ValueError("require finite nonnegative exponent")
    beta=1+z
    a=tilt(source,1/beta)
    b=np.full_like(a,1/len(a))
    angle=.5*_distance(a,b)
    if angle==0:
        return 0.,0.
    left,right=2*np.sqrt(a),2*np.sqrt(b)
    # Constant energy of each coordinate along the spherical geodesic.
    c=(angle/np.sin(angle))**2*((left-right)**2+
                              4*np.sin(angle/2)**2*left*right)
    skew=c@(np.log(b)-np.log(a))
    return float(2*beta*angle**2),float(-beta*(2*beta-1)*skew/12)
