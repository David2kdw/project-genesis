"""Scalar diffusion crossing for dX=(lam-X^2)dt+dW. Units are scaled time.

Numerics are intended for -4 <= lam <= 1, not a rare-event estimator at
large barriers. The Airy mean and an independent quadrature are included.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import exp,inf,isfinite,pi,sqrt

import numpy as np
from scipy.integrate import quad,solve_ivp
from scipy.special import airy,erfc,roots_legendre


def _valid(lam):
    if not -4.<=lam<=1.:
        raise ValueError("passage solver calibrated for -4 through 1")


def mean(lam):
    _valid(lam)
    ai,_,bi,_ = airy(2.**(2./3.)*lam)
    return 2.**(1./3.)*pi*pi*(ai*ai+bi*bi)


def integral(lam,start=inf):
    """Integrate the density of the displacement (w-y)^.5 in the Green integral."""
    _valid(lam)
    if np.isnan(start):
        raise ValueError("nonfinite start")
    if start==-inf:
        return 0.
    def f(t):
        w = 1. if start==inf else .5*erfc(-sqrt(2.)*t*(start+.5*t*t))
        return exp(-t**6/6.+2*lam*t*t)*w
    v,err = quad(f,0.,6.,epsabs=5.e-14,epsrel=4.e-13,limit=200)
    if err>1.e-10:
        raise ArithmeticError("mean quadrature failed")
    return 2*sqrt(2*pi)*v


@dataclass(frozen=True,slots=True)
class Law:
    mean: float
    variance: float
    laplace: tuple[float,...]


def _tails(lam,s,order):
    """Asymptotic coefficients of derivative of mean, variance and minus log transform."""
    a = np.zeros((order+1,2+len(s)))
    a[2,0],a[2,2:] = 1.,s
    for h in range(1,order-1):
        t = a[h+2]
        t[:] = lam*a[h]-.5*(h-1)*a[h-1]
        for i in range(2,h-1):
            t[1] += a[i,0]*a[h-i,0]
            t[2:] -= .5*a[i,2:]*a[h-i,2:]
    return a[2:]


def passage(lam,starts=(inf,0.),s=(.1,.5),*,radius=13.,order=18,tol=2.e-11):
    """Means, variances and transforms at finite starts and entrance +infinity.

    Integrate log-derivatives backward (stable orientation), using inverse
    powers at both endpoints only. Re-run with a larger radius as a check.
    """
    _valid(lam)
    starts,s = tuple(float(x) for x in starts),np.asarray(s,dtype=float)
    if (not 7.<=radius<=40. or not 8<=order<=27 or not 2.5e-14<=tol<=1.e-6
        or any(x!=inf and not abs(x)<=radius for x in starts)
        or s.ndim!=1 or not (np.isfinite(s)&(s>=0)&(s<=4.)).all()):
        raise ValueError("invalid passage controls")
    sol,total,_ = _solution(lam,s,radius,order,tol)
    d = 2+len(s)
    laws = []
    for x in starts:
        v = total if x==inf else total-sol.sol(x)[d:]
        if not (np.isfinite(v).all() and np.all(v> -1.e-12)):
            raise ArithmeticError("passage solution failed")
        laws.append(Law(v[0],v[1],tuple(np.exp(-v[2:]))))
    return laws


def _solution(lam,s,radius,order,tol):
    a = _tails(lam,s,order)
    n = np.arange(2,order+1,dtype=float)[:,None]
    deriv = np.sum(a*radius**(-n),0)
    upper = np.sum(a*radius**(1-n)/(n-1),0)
    lower = np.sum(a*radius**(1-n)*(-1.)**n/(n-1),0)
    d = 2+len(s)
    def rhs(x,y):
        p = y[:d]
        v = np.empty_like(y)
        v[:d] = 2.*(x*x-lam)*p
        v[0] -= 2.
        v[1] -= 2.*p[0]*p[0]
        v[2:d] += p[2:]**2-2.*s
        v[d:] = -p
        return v
    sol = solve_ivp(rhs,(radius,-radius),np.r_[deriv,upper],method="DOP853",dense_output=True,
                    rtol=tol,atol=tol*1.e-3)
    if not sol.success:
        raise ArithmeticError(sol.message)
    total = sol.y[d:,-1]+lower
    return sol,total,a


def discounted_table(lam,bins=8192,s=(.1,.5)):
    """Tabulate (1+x²) u'(x), for u(x) = E_x exp(-s T), in x/(1+|x|).

    For control variates only. Continue far tails by the truncated asymptotic
    series used in passage(). Small errors here do not bias the estimates.
    """
    _valid(lam)
    s = np.asarray(s,dtype=float)
    if (not 32<=bins<=65536 or bins%2 or s.ndim!=1 or not len(s)
            or not ((s>0)&(s<=4)).all()):
        raise ValueError("invalid grid or transform")
    R = 13.
    sol,total,a = _solution(lam,s,R,18,2.e-11)
    t = np.linspace(-1.,1.,bins+1)[1:-1]
    x = t/(1.-abs(t))
    middle = abs(x)<=R
    y = np.empty((len(s),bins+1))
    y[:,0],y[:,-1] = -s,-s*np.exp(-total[2:])
    tail = x[~middle,None]
    n = np.arange(2,len(a)+2,dtype=float)
    slope = (tail**(-n))@a[:,2:]
    loglap = (tail**(1.-n)/(n-1.))@a[:,2:]-total[2:]*(tail>0.)
    y[:,1:-1][:,~middle] = (-(1.+tail*tail)*slope*np.exp(loglap)).T
    z = sol.sol(x[middle])
    y[:,1:-1][:,middle] = (-(1.+x[middle]**2)*z[2:2+len(s)]
                           *np.exp(z[4+len(s):]-total[2:,None]))
    if not np.isfinite(y).all() or np.any(y>=0.):
        raise ArithmeticError("transform derivative failure")
    return y


def slope_table(lam,bins=8192):
    """(1+x^2)m'(x) on a regular grid in u=x/(1+abs(x)). Endpoints are limits."""
    _valid(lam)
    if not 32<=bins<=65536 or bins%2:
        raise ValueError("use an even number of bins")
    grid = np.linspace(-1.,1.,bins+1)
    z = grid[1:-1]/(1.-np.abs(grid[1:-1]))
    a = 1./(1.+z*z)
    v = np.zeros_like(z)
    u,w = roots_legendre(24)
    for l,r in zip((0,.5,1,2,4,8,16,32,64,128),(.5,1,2,4,8,16,32,64,128,256)):
        for t,k in zip(l+(u+1.)*(r-l)*.5,w*(r-l)):
            v += k*np.exp(-2.*t*a*(z*z-lam+t*a*(z+t*a/3.)))
    return np.r_[1.,v,1.]


def slope(lam,x):
    """Reference slope for the mean duration from x, evaluated by quadrature."""
    _valid(lam)
    a = 1./(1.+x*x)
    def integrand(t):
        return exp(-2.*t*a*(x*x-lam+t*a*(x+t*a/3.)))
    return 2.*a*quad(integrand,0,256,points=[1,2,4,8,16,32,64],epsabs=1.e-13,
                     epsrel=2.e-13,limit=200)[0]
