"""Midpoint quadrature for H4h. Compare genesis.terminal.scalar on small grids."""
from __future__ import annotations

import ctypes as ct
from functools import lru_cache
from pathlib import Path

import numpy as np

from genesis.finite import integer
from genesis.terminal import Families,amplitudes
from .numpy_kernel import DENSE,build_numpy_kernel


@lru_cache
def library():
    source = Path(__file__).with_suffix(".cpp")
    dll = ct.CDLL(str(build_numpy_kernel(source,"terminal_clock")))
    dll.terminal_clock.argtypes = [DENSE,ct.c_int,DENSE,ct.c_int,DENSE]
    dll.terminal_clock.restype = ct.c_int
    return dll


def forecasts(model,K,gap,stop,q=4096):
    stop = integer(stop,"last age",1,10**6)
    K = integer(K,"K",1,10**14)
    q = integer(q,"bins",1,10**6)
    if model.critical.service.retry!=1 or not 0.<gap<model.z.B/4.:
        raise ValueError("prism parameters")
    v = amplitudes(model,K,q)
    c = Families.of(model).constant()[0]
    p = np.asarray([model.z.a,model.z.theta,model.z.B,model.z.B-gap,K,c])
    y = np.empty((stop+1,2))
    err = library().terminal_clock(p,q,v,stop,y)
    if err or not np.isfinite(y).all() or np.any(y<0.) or np.any(y>1.+1.e-12):
        raise ArithmeticError("clock integration")
    return np.minimum(y,1.)
