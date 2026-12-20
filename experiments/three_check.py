"""Independent checks of the mid-size rule by direct histories and normal integrals."""
from __future__ import annotations

from math import pi,sqrt

import mpmath as mp
import numpy as np
from scipy.integrate import quad_vec
from scipy.special import ndtr
from scipy.stats import binom

from .common import table
from .three import OUT,CUTS,LEVELS

SEED = 64710000
N = 131072


def step_read(y):
    center = y[:,:64].mean(axis=1)
    hi = y[:,64:].max(axis=1)-center
    lo = center-y[:,64:].min(axis=1)
    values = np.r_[0.,np.array(LEVELS)/100]
    if len(values)!=1+len(CUTS) or not np.all(np.diff(values)>=0):
        raise ValueError("invalid step function")
    def response(x):
        return values[np.searchsorted(np.array(CUTS)/100,x)]
    return center+response(hi)-response(lo)


def simulate():
    rng = np.random.default_rng(SEED)
    vals = []
    for _ in range(N//128):
        d = rng.normal(scale=sqrt(2.),size=128)
        ages = rng.random((128,4096))<1/512
        y = -3.+ages*d[:,None]+rng.normal(scale=1/sqrt(8),size=ages.shape)
        loss = (step_read(y)-(-3.+d))**2
        vals.append(loss)
    a = np.concatenate(vals)
    return a.mean(),a.std(ddof=1)/sqrt(N)


def numerical_middle():
    """Integrate over the conditional relative fresh level instead of the maximum."""
    t = np.array(CUTS)/100
    level = np.array(LEVELS)/100
    d = np.diff(np.r_[0.,level])
    a = level+np.r_[0.,level[:-1]]
    def phi(x):
        return np.exp(-.5*x*x)/sqrt(2*pi)
    p = 1/512
    n = 4032
    out = 57*binom.sf(5,64,p)
    for r in range(6):
        q = r/64
        u = 2*(1-q)**2+1/512
        w = sqrt(2*q*q+1/512+.125)
        cov = -2*q*(1-q)+1/512
        old = n*(1-p)*((a+sqrt(2*u/pi))*ndtr(-t/w)+2*max(-cov,0.)*phi(t/w)/w)
        def integrand(x):
            tail = -np.expm1(n*np.log1p(-p*ndtr(sqrt(8)*(x-t))))
            return tail*(a-2*x)*phi(x/sqrt(u))/sqrt(u)
        fresh,error = quad_vec(integrand,-20.,20.,epsabs=1.e-12,epsrel=1.e-12)
        if error>1.e-9:
            raise ArithmeticError("normal integration unresolved")
        out += binom.pmf(r,64,p)*(u+2*d@(old+fresh))
    return out


def numerical_large():
    with mp.workdps(75):
        p = mp.mpf(2)**-30
        m = 2**40
        def f(d):
            return d*d*mp.exp(-d*d/4+2*m*mp.log1p(-p*p*mp.exp(8*d*d)/(4*(1-p))))/mp.sqrt(mp.pi)
        return float(mp.quad(f,[0,1,1.25,1.375,1.5]))


if __name__=="__main__":
    mu,se = simulate()
    table(OUT/"three_check.csv",[dict(m=4096,n=N,seed=SEED,step_mean=mu,se=se,
        small=2*(1-1/sqrt(8))**4,mid=numerical_middle(),large=numerical_large())])
