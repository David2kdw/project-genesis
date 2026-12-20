"""F5e. Independent second-order identity and deterministic reference diagnostic."""
from __future__ import annotations

import ctypes as ct
from functools import lru_cache
from math import pi,sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import dawsn, erfcx

from genesis.exchange import Competition, initial_delay, rapid, scaled_slope
from genesis.finite import integer
from .exchange import library, lookup, parameters
from .numpy_kernel import DENSE


def second():
    m = Competition.limit(1.)
    return .5*m.b*sqrt(pi*m.v/m.c)*(m.b/m.c-3*pi/8)


def numerical():
    m = Competition.limit(1.)
    def fn(z):
        phi = 2*m.b/m.c*sqrt(pi)*z*erfcx(z)+3*(float(scaled_slope(z*z))-1)
        return dawsn(z)*phi/z
    return .5*m.b*sqrt(m.v/m.c)*quad(fn,0.,np.inf,epsabs=1.e-11,epsrel=1.e-11)[0]


@lru_cache
def terms():
    q = np.exp2(np.arange(-48*1024,48*1024+1)/1024.)
    w = 1-scaled_slope(q)
    high = q*w
    diff = np.sqrt(pi*q)*erfcx(np.sqrt(q))-high
    # Stable large-argument evaluations by an integrated asymptotic series.
    mask = q>=256.
    z = q[mask]
    h = np.ones_like(z)
    e = np.ones_like(z)
    for k in range(12,1,-1):
        h = 1.-k*h/z
        e = 1.-(k-.5)*e/z
    high[mask] = h
    w[mask] = h/z
    # A_1 = 1 -.5 e/z. Expand the second term to avoid subtracting units.
    first = np.ones_like(z)
    for k in range(12,2,-1):
        first = 1.-k*first/z
    diff[mask] = (2*first-.5*e)/z
    return np.column_stack((w,high,diff))


@lru_cache
def lib():
    dll = library()
    dll.simulate_residual.argtypes = [ct.c_void_p,ct.c_int,DENSE,DENSE,DENSE,DENSE,DENSE]
    dll.simulate_residual.restype = ct.c_int
    dll.eval_residual.argtypes = [ct.c_int,DENSE,DENSE,DENSE,DENSE]
    dll.eval_residual.restype = None
    return dll


def check(pairs):
    pairs = np.ascontiguousarray(pairs,dtype=float)
    if pairs.ndim!=2 or pairs.shape[1]!=2 or len(pairs)>10**7:
        raise ValueError("need pairs")
    p = parameters(Competition.limit(1.),"aligned",.02)
    result = np.empty_like(pairs)
    lib().eval_residual(len(pairs),p,terms(),pairs,result)
    return result


def estimate(rng,eta,opening,n,dt,growth,cut):
    n = integer(n,"path count",1,10**6)
    if not (eta>0. and opening in ("aligned","fair")):
        raise ValueError("requires a positive exchange and dense entrance")
    m = Competition.limit(eta)
    p = parameters(m,opening,dt,growth,cut)
    reference = np.zeros(1)
    z = np.zeros((n,3))
    with rng.bit_generator.lock:
        err = lib().simulate_residual(rng.bit_generator.ctypes.bit_generator,n,p,terms(),
                                      lookup(),z,reference)
    if err or not np.all(z[:,2]>0) or not np.isfinite(z).all():
        raise ArithmeticError(f"residual calculation failed, status {err}")
    exact = 2*initial_delay()/m.b-1/m.c if opening=="aligned" else 0.
    main = eta*(eta*z[:,1]-rapid(opening))
    plain = .5*m.b*eta*(z[:,0]-exact)
    adjusted = .5*m.b*eta*(z[:,0]-reference[0])
    return main,plain,adjusted,z[:,2]
