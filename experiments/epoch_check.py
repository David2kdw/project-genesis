"""D2e. Integrate the expectation over ordinary Gaussian noise instead of a Fourier mixture."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import product
from math import exp,log,pi,sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import gammaln

from .common import table
from .orientation import B,S,Difference,OUT


@lru_cache(maxsize=131072)
def binary(x):
    """Direct expectation of posterior variance. Even-integrand form."""
    if x>1500:
        return 0.
    a = sqrt(x)
    def inner(z):
        r = exp(-a*z)
        return exp(-.5*z*z)*(2*r/(1+r*r))
    # Normal density beyond 12 is negligible for the selected budgets.
    y,_ = quad(inner,0.,12.,epsabs=2.e-14,epsrel=2.e-13)
    return sqrt(2/pi)*exp(-.5*x)*y


@lru_cache(None)
def exact_count(s,k):
    """Integrate over sqrt(U). The rescaling resolves the narrow peak when k/s is large."""
    alpha = k/s
    scale = sqrt(1+alpha)
    def inner(v):
        y = v/scale
        return v*v*exp(-y*y)*binary(alpha*y*y)
    mass,_ = quad(inner,0.,14.,epsabs=5e-14,epsrel=2.e-12)
    return 2*mass/(sqrt(pi)*scale**3)


def erasure(s,b):
    n = np.arange(int(b+18*sqrt(b+1)+45))
    p = np.exp(n*log(b)-gammaln(n+1)-b)
    assert abs(p.sum()-1.) < 1.e-11
    k = n[p>1.e-32]
    return float(np.average([exact_count(s,float(j)) for j in k],weights=p[k]))


def noisy(s,b):
    a = b*log(4.)
    floor = binary(a)
    scale = sqrt(s+a)
    def inner(v):
        x = (v/scale)**2
        return v*v*exp(-s*x)*(binary(a*max(0.,1-binary(x)))-floor)
    val,_ = quad(inner,0.,14.*scale,points=[.5,2.,6.,12.] if scale>=1 else [.5,2.],
                 epsabs=3.e-12,epsrel=2.e-11,limit=200)
    return .5*floor + 2/sqrt(pi)*(sqrt(s)/scale)**3*val


def check(pair):
    s,b = pair
    a,c = noisy(s,b),erasure(s,b)
    x,y = Difference(b,24).risks(s)
    delta = max(abs(a/x-1),abs(c/y-1))
    if delta>1.e-8 or (a-c)*(x-y)<0:
        raise ArithmeticError((s,b,a,c,x,y))
    return dict(noise=s,total_bits=b,normal=a,poisson=c,
                diff=c-a,max_relative_error=delta)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    flags = parser.parse_args()
    with ProcessPoolExecutor(flags.workers) as pool:
        rows = list(pool.map(check,product(S,B),chunksize=len(B)))
    print(max(rows,key=lambda d:d["max_relative_error"]))
    table(OUT/"quadrature.csv",rows)
