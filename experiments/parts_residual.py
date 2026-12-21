"""H4i. Backward angular mean, variance reduction, and scheduled comparison."""
from __future__ import annotations

import ctypes as ct
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.linalg import solve_banded

from genesis.finite import integer
from genesis.saddle import coefficients,explicit_sites
from .numpy_kernel import build_numpy_kernel,INT,DENSE


@dataclass(frozen=True,slots=True)
class Potential:
    freq: int
    initial: float
    gradient: np.ndarray
    saturation: float
    rate: float
    entrance: float
    center_ds: float
    entrance_ds: float

    def native(self,c):
        z = coefficients(c.rule,c.service)
        bins = integer(self.gradient.shape[1]-1,"angular intervals",4,32768)
        steps = integer(len(self.gradient)-1,"time steps",1,1<<20)
        if self.gradient.shape!=(steps+1,bins+1):
            raise ValueError("gradient dim")
        info = np.array([bins,steps,self.freq,z.theta,z.beta,c.m/(c.K*(1+z.beta)*z.L),
                         c.m*z.D,self.saturation/c.m**2,self.rate/(c.m*z.D)])
        if not (np.all(np.isfinite(info)) and 0<=info[7]<=1 and info[8]>=0 and self.freq>0):
            raise ValueError("invalid schedule")
        return info,self.gradient


def backwards(z,gamma,bins=768,freq=96,stop=20):
    """Backward implicit midpoint-coefficient SDIRK and stationary continuation."""
    cost = z.expense(gamma)
    if cost.slope and not cost.rate:
        raise ValueError("need a bounded limiting cost")
    limiting = cost.at(0.)+(cost.slope/cost.rate if cost.rate else 0.)
    bins = integer(bins,"angular intervals",8,32768)
    freq = integer(freq,"time resolution",2,8192)
    steps = freq*integer(stop,"horizon",1,256)
    if bins%2 or (steps+1)*(bins+1)>40_000_000:
        raise ValueError("unsupported mesh")
    h = np.pi/bins
    angle = h*np.arange(-bins//2+1,bins//2+1)
    s,c = np.sin(angle),np.cos(angle)
    c[-1] = 0.
    mu0,mu1,d = (-s*s-s*c**3)/h,c*c/h,.5*c**4/h**2

    def rates(q):
        drift = mu0-q*mu1
        down = np.maximum(0.,-drift)
        ok = (d>0)&(np.abs(drift)<=48*d)&(drift!=0)
        down[ok] = drift[ok]/np.expm1(drift[ok]/d[ok])
        down[drift==0] = d[drift==0]
        up = np.maximum(0.,down+drift)
        ab = np.zeros((3,bins))
        ab[0,1:] = -up[:-1]
        ab[1,:] = up+down
        ab[2,:-1] = -down[1:]
        return ab

    # At the terminal date use the stationary mean at the limiting penalty.
    v = solve_banded((1,1),rates(limiting),np.ones(bins))
    gradient = np.empty((steps+1,bins+1))
    a = 1.-np.sqrt(.5)
    early = np.empty((3,2))
    for j in range(steps,-1,-1):
        if j<steps:
            mat = rates(cost.at((j+.5)/freq))*(a/freq)
            mat[1] += 1.
            y = solve_banded((1,1),mat,v+a/freq,check_finite=False)
            v = solve_banded((1,1),mat,v+(y-v)*((1.-a)/a)+a/freq,check_finite=False)
        if j<3:
            early[j] = v[bins//2-1],v[-1]
        gradient[j] = np.gradient(np.r_[0.,v],h,edge_order=2)
    if not np.isfinite(gradient).all() or np.min(gradient)<0.:
        raise ArithmeticError("nonmonotonic potential")
    gradient.setflags(write=False)
    ds = freq*(-1.5*early[0]+2.*early[1]-.5*early[2])
    return Potential(freq,v[bins//2-1],gradient,limiting/z.C,cost.rate,v[-1],*ds)


@lru_cache
def library():
    src = Path(__file__).with_name("parts_scheduled.cpp")
    headers = tuple(src.with_name(k) for k in ("parts_control.hpp","blind.hpp","allocation.hpp"))
    dll = ct.CDLL(str(build_numpy_kernel(src,"parts_scheduled",headers=headers)))
    k,i = ct.c_int64,ct.c_int
    dll.scheduled_run.argtypes = [ct.c_void_p,k,DENSE,i,k,k,k,DENSE,DENSE,DENSE,INT,INT]
    dll.scheduled_run.restype = i
    return dll


def scheduled(rng,c,n,potential,cap=100000000):
    K = integer(c.K,"capacity",2,999999999)
    n = integer(n,"histories",1,10**6)
    now = integer(c.init,"initial",1,K)
    cut = integer(c.cut,"low",0,now-1)
    cap = integer(cap,"limit",1,10**10)
    info,table = potential.native(c)
    z = coefficients(c.rule,c.service)
    p = np.r_[explicit_sites(c.rule,z.B,1.).ravel(),c.service.retry]
    hits = np.empty((n,2),np.int64)
    control = np.empty(n)
    first = np.empty((n,5),np.int64)
    with rng.bit_generator.lock:
        err = library().scheduled_run(rng.bit_generator.ctypes.bit_generator,K,p,n,now,cut,cap,
                                       info,table,control,hits,first)
    if err==3:
        raise TimeoutError("scheduled trial censored")
    if err:
        raise ArithmeticError("scheduled sampler error")
    low,end = hits.T
    shown,V,f,r,e = first.T
    if (np.any(low<1) or np.any(low>end) or np.any(first<0) or np.any(shown>now)
        or np.any(f+r>V) or np.any(e>r) or np.any(V>2*now) or np.any(f+e>K)
        or np.any((f+e<=cut)!=(low==1)) or not np.isfinite(control).all()):
        raise ArithmeticError("invalid scheduled output")
    return hits,control,first
