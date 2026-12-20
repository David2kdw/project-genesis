"""Experimental implementation of positivity-preserving stochastic splitting."""
from __future__ import annotations

import ctypes as ct
from functools import lru_cache
from pathlib import Path

import numpy as np

from genesis.exchange import Competition, scaled_slope
from genesis.finite import integer
from .numpy_kernel import build_numpy_kernel, DENSE


@lru_cache(maxsize=1)
def library():
    lib = ct.CDLL(str(build_numpy_kernel(Path(__file__).with_suffix(".cpp"),"exchange")))
    start = [ct.c_void_p, ct.c_int, DENSE, DENSE]
    lib.simulate_exchange.argtypes = start+[ct.c_int, DENSE, DENSE, DENSE]
    lib.split_test.argtypes = start+[DENSE]
    lib.simulate_exchange.restype = lib.split_test.restype = ct.c_int
    return lib


@lru_cache(maxsize=1)
def lookup():
    return scaled_slope(np.exp2(np.arange(-48*512,48*512+1)/512))


def parameters(model: Competition, launch, dt, growth=.04, start=.00025):
    if isinstance(launch, str):
        t = start/max(1.,model.eta)
        p,n,acc = model.entrance(launch, t)
    else:
        t = acc = 0.
        p,n = launch
    z = np.array([model.c,model.b,model.v,model.eta,t,dt,growth,p,n,acc],float)
    if z.shape!=(10,) or (not np.isfinite(z).all() or min(p,n)<0 or p+n<=0 or
                          dt<=0 or growth<=0):
        raise ValueError("invalid integrator input")
    return z


def samples(rng, model, launch, trials, dt, *, growth=.04, start=.00025, checks=()):
    """Return left/right absorption endpoints, within-step time, excess, steps and trace."""
    trials = integer(trials,"trials",1,2*10**6)
    params = parameters(model, launch, dt, growth, start)
    times = np.ascontiguousarray(checks, float)
    if (times.ndim!=1 or times.size*trials>10**7 or not np.isfinite(times).all() or
            np.any(times<=params[4]) or np.any(np.diff(times)<=0)):
        raise ValueError("invalid observation schedule")
    data = np.zeros((trials,5))
    trace = np.zeros((trials,len(times),2))
    with rng.bit_generator.lock:
        status = library().simulate_exchange(rng.bit_generator.ctypes.bit_generator,
                                              trials,params,lookup(),len(times),times,data,trace)
    if status:
        raise ArithmeticError(f"exchange integrator failed with status {status}")
    if not (np.all(data[:,0] <= data[:,2]) and np.all(data[:,2] <= data[:,1])
            and np.all(data[:,4]>0) and np.isfinite(data).all() and
            np.all((trace.sum(axis=2)>0)==(data[:,1,None]>times))):
        raise ArithmeticError("invalid absorption output")
    return data,trace


def step_check(rng, model, pair, trials, dt):
    params = parameters(model, pair, dt)
    trials = integer(trials,"trials",1,10**6)
    data = np.empty((trials,5))
    with rng.bit_generator.lock:
        status = library().split_test(rng.bit_generator.ctypes.bit_generator,
                                      trials,params,lookup(),data)
    if status:
        raise ArithmeticError("substep test failed")
    return data
