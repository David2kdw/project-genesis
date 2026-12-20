"""H3d. Draw both matched graphs via group totals and conditional allocation."""
from __future__ import annotations

import ctypes as ct
from functools import lru_cache
from pathlib import Path

import numpy as np

from genesis.finite import integer
from genesis.regular import GRAPHS,SIZE
from genesis.traffic import rates
from .numpy_kernel import INT,DENSE,build_numpy_kernel

FIELDS = ("time","previous","current","pairs","visible","viable","active")


@lru_cache
def library():
    path = Path(__file__).with_suffix(".cpp")
    headers = [path.with_name(h) for h in ("allocation.hpp","blind.hpp")]
    dll = ct.CDLL(str(build_numpy_kernel(path,"regular",headers=headers)))
    i,n = ct.c_int,ct.c_int64
    dll.regular_run.argtypes = [ct.c_void_p,i,n,DENSE,i,INT,i,INT,INT,INT,INT]
    dll.regular_run.restype = i
    return dll


def simulate(rng,rule,K,kind,initial,worlds,times):
    """Return pre/post counts, active and previous labels, and low/empty passages."""
    K = integer(K,"capacity",1,1<<27)
    n = integer(worlds,"worlds",1,10**6)
    rates(rule)
    v = np.asarray(initial)
    if (v.shape!=(2,SIZE) or v.dtype.kind not in "iu" or
        np.any(v<0) or np.any(v>K) or np.any(v.sum(1)>K)):
        raise ValueError("expected two census layers")
    t = np.asarray(times)
    if (t.ndim!=1 or not len(t) or t.dtype.kind not in "iu" or t[0]<1 or t[-1]>10**6
        or np.any(t[1:]<=t[:-1]) or n*len(t)>750000):
        raise ValueError("invalid dates")
    t = np.ascontiguousarray(t,dtype=np.int64)
    v = np.ascontiguousarray(v,dtype=np.int64)
    access = GRAPHS.index(kind)+3
    p = np.ascontiguousarray(rule.delivered()[0,[rule.d,0]].ravel())
    raw = np.empty((n,len(t),len(FIELDS)),np.int64)
    ids = np.empty((n,len(t),2,SIZE),np.int64)
    events = np.empty((n,2),np.int64)
    with rng.bit_generator.lock:
        err = library().regular_run(rng.bit_generator.ctypes.bit_generator,access,K,p,n,v,
                                    len(t),t,raw,ids,events)
    if err:
        raise ArithmeticError(f"regular graph sampler error {err}")
    d = {key:raw[...,i] for i,key in enumerate(FIELDS)}
    if (np.any(d["time"]!=t) or np.any(d["active"]!=ids[:,:,0].sum(-1))
        or np.any(d["current"]!=ids[:,:,1].sum(-1)) or np.any(ids<0)
        or np.any((ids[:,:,1]==0)&(ids[:,:,0]>0)) or np.any(d["visible"]>d["pairs"])
        or np.any(ids[:,:,0]>2*ids[:,:,1]) or np.any(d["active"]>K)
        or np.any((d["active"]==0)!=((events[:,1,None]>=0)&(events[:,1,None]<=t)))):
        raise ArithmeticError("label, passage or capacity failure")
    return raw,ids,events
