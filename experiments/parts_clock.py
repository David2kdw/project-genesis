"""Spatial discretization and stochastic oscillator for H4g."""
from __future__ import annotations

import ctypes as ct
from functools import lru_cache
from pathlib import Path

import numpy as np

from genesis.finite import integer
from .numpy_kernel import DENSE,build_numpy_kernel


@lru_cache
def library():
    src = Path(__file__).with_suffix(".cpp")
    dll = ct.CDLL(str(build_numpy_kernel(src,"parts_clock")))
    i = ct.c_int
    dll.grid_clock.argtypes = [DENSE,i,i,i,DENSE,DENSE]
    dll.grid_clock.restype = i
    dll.oscillator_clock.argtypes = [ct.c_void_p,DENSE,i,i,i,DENSE]
    dll.oscillator_clock.restype = i
    return dll


def setup(c,freq,stop):
    freq = integer(freq,"time resolution",4,8192)
    stop = integer(stop,"scaled time",1,512)
    return np.array([c.offset,c.slope,c.rate],dtype=float),freq,freq*stop


def grid(cost,m,freq,stop=96):
    m = integer(m,"angular intervals per side",10,10000)
    p,freq,steps = setup(cost,freq,stop)
    s = np.empty(steps+1)
    info = np.empty(4)
    code = library().grid_clock(p,m,freq,steps,s,info)
    if code or not np.isfinite(s).all():
        raise ArithmeticError("grid failed")
    end = int(info[3])
    time = np.arange(steps+1)/freq
    value = dict(m=m,freq=freq,steps=end,terminal=s[end],most_negative=info[0],
                 increase=info[1],max_drop=info[2],mean=np.trapezoid(s,time),
                 second=2.*np.trapezoid(s*time,time))
    value["variance"] = value["second"]-value["mean"]**2
    for i,a in enumerate((.1,.5),1):
        value["lap"+str(i)] = 1.-a*np.trapezoid(s*np.exp(-a*time),time)
    return time,s,value


def oscillator(rng,cost,n,freq,stop):
    n = integer(n,"histories",1,10**6)
    p,freq,steps = setup(cost,freq,stop)
    z = np.empty((n,2))
    with rng.bit_generator.lock:
        code = library().oscillator_clock(rng.bit_generator.ctypes.bit_generator,p,n,freq,steps,z)
    if (code or np.any((z<=0)&(z!=-1)) or np.any(z>stop) or not np.isfinite(z).all()):
        raise ArithmeticError("oscillator failure")
    return z
