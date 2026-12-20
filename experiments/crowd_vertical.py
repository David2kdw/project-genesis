"""Optional shared evaluation for G4. No random sampling."""
import ctypes as ct
from functools import lru_cache
from pathlib import Path

import numpy as np

from genesis.crowdclock import start
from .numpy_kernel import build_numpy_kernel,DENSE


@lru_cache
def library():
    src = Path(__file__).with_suffix(".cpp")
    lib = ct.CDLL(str(build_numpy_kernel(src,"crowd_vertical")))
    lib.backward_crowd.argtypes = [ct.c_int]*3+[DENSE]*5
    lib.backward_crowd.restype = None
    return lib


def verticals(specs,h,s,*,collision_only=False):
    """Accept exactly the two shared arrival and two shared family schedules."""
    base = specs["matched"]
    T,p = base.T,base.p
    N,dual,taylor = start(base,h,s)
    if len(s)>2**21:
        raise ValueError("frequency cut too high")
    line = np.stack([s.real,s.imag]).astype(float,order="C")
    (r0,r1),(t0,t1) = base.coefficients()
    b = base.law.pair
    setup = np.array([*dual,p.local,r0,r1,t0,t1],dtype=float)
    a = np.ascontiguousarray(np.column_stack([specs[k].opportunities.sum(axis=1)
                                                for k in ("matched","assembly")])/b,dtype=float)
    if a.shape!=(T+1,4):
        raise ValueError("invalid exposure schedule")
    ret = {}
    for group in (("matched","assembly"),("family","collision")):
        if collision_only and group[0]=="matched":
            continue
        clear = np.ascontiguousarray(specs[group[0]].q,dtype=float)
        if clear.shape!=(T,):
            raise ValueError("invalid service schedule")
        buf = np.empty((4,len(s)))
        library().backward_crowd(len(s),T,N,line,setup,a,clear,buf)
        for i,k in zip((0,2),group):
            spec = specs[k]
            if (spec.law!=base.law or spec.T!=T or not np.array_equal(spec.q,clear) or
                    not np.array_equal(spec.opportunities.sum(axis=1)/b,a[:,i:i+2])):
                raise ValueError("a common schedule is required")
            phi = np.exp(-buf[i]-1j*buf[i+1])
            if not np.isfinite(phi).all() or np.max(np.abs(phi))>1.+1.e-9:
                raise ArithmeticError("invalid shared vertical transform")
            ret[k] = phi,taylor,spec.budget()/h
    return ret
