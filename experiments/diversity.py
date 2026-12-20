"""Adaptive filters on a finite cross-only population, forked at a fixed census."""
from __future__ import annotations

import ctypes as ct
from functools import lru_cache
from pathlib import Path

import numpy as np

from genesis.diversity import ARMS
from genesis.finite import integer
from genesis.provision import Users
from .provision import parameters
from .numpy_kernel import INT,DENSE,build_numpy_kernel

FIELDS = ("time","active","labels","concentration","area","own","lost","clip","negative",
          "moved","pairs","visible","expected","richness","uneven")
EVENTS = ("r13","r12","low","extinct")


@lru_cache
def library():
    path = Path(__file__).with_suffix(".cpp")
    headers = [path.with_name(h) for h in ("allocation.hpp","blind.hpp","provider.hpp")]
    dll = ct.CDLL(str(build_numpy_kernel(path,"diversity",headers=headers)))
    i,n = ct.c_int,ct.c_int64
    dll.diversity_run.argtypes = [ct.c_void_p,i,n,i,i,DENSE,n,i,INT,INT,INT,DENSE,INT]
    dll.diversity_run.restype = i
    dll.diversity_filter.argtypes = [i,n,n,n,n,DENSE]
    dll.diversity_filter.restype = i
    return dll


def simulate(rng,rule,K,initial,arm,start,times):
    """Initial and returned rows have shape (worlds, current/previous, labels)."""
    K = integer(K,"capacity",1,1<<20)
    start = integer(start,"start",0,10**6)
    v = np.asarray(initial)
    if (v.ndim!=3 or v.dtype.kind not in "iu" or v.shape[1]!=2
        or not 1<=v.shape[2]<=128 or not 1<=len(v)<=10**6 or np.any(v<0)
        or np.any(v>K) or np.any(v.sum(2)>K) or np.any((v[:,0]>0)&(v[:,1]==0))):
        raise ValueError("unexpected initial sizes, counts or support")
    n,_,k = v.shape
    t = np.asarray(times)
    if (t.ndim!=1 or t.dtype.kind not in "iu" or not len(t) or t[0]<start or t[-1]>10**6
        or np.any(t[1:]<=t[:-1]) or n*len(t)*len(FIELDS)>64_000_000):
        raise ValueError("unexpected schedule")
    t = np.ascontiguousarray(t,dtype=np.int64)
    v = np.ascontiguousarray(v,dtype=np.int64)
    _,params = parameters(Users(rule,((0,0),)))
    out = np.empty((n,len(t),len(FIELDS)))
    final = np.empty_like(v)
    first = np.empty((n,len(EVENTS)),dtype=np.int64)
    which = ARMS.index(arm)
    with rng.bit_generator.lock:
        err = library().diversity_run(rng.bit_generator.ctypes.bit_generator,k,K,n,which,params,
                                       start,len(t),t,v,final,out,first)
    if err:
        raise ArithmeticError(f"diversity kernel error {err}")
    d = {z:out[...,i] for i,z in enumerate(FIELDS)}
    if (not np.isfinite(out).all() or np.any(d["time"]!=t)
        or np.any(np.diff(d["labels"],axis=-1)>0)
        or np.any(d["active"]>K) or np.any(d["visible"]>d["pairs"])
        or np.any(d["own"]>d["visible"]) or np.any(d["lost"]>d["pairs"]-d["visible"])
        or np.any(d["active"][:,-1]!=final[:,0].sum(-1))
        or np.any(d["labels"][:,-1]!=(final[:,0]>0).sum(-1))
        or np.any((first!=-1)&((first<start)|(first>t[-1])))):
        raise ArithmeticError("adaptive census mismatch")
    return out,first,final
