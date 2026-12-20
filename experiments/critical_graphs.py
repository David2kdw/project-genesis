"""H4b. Finite graph comparisons with both censored and complete passages."""
from __future__ import annotations

import ctypes as ct
from functools import lru_cache
from pathlib import Path

import numpy as np

from genesis.finite import integer
from genesis.regular_clock import GRAPHS
from .critical_plan import MARKS
from .numpy_kernel import INT,DENSE,build_numpy_kernel

EVENTS = ("low","extinct",*MARKS,"entry")
FIRST = ("visible","viable","first","retry","extra")


@lru_cache
def library():
    src = Path(__file__).with_suffix(".cpp")
    headers = [src.with_name(h) for h in ("blind.hpp","allocation.hpp","regular_contacts.hpp")]
    dll = ct.CDLL(str(build_numpy_kernel(src,"critical_graphs",headers=headers)))
    i,k = ct.c_int,ct.c_int64
    dll.critical_run.argtypes = [ct.c_void_p,i,k,DENSE,i,INT,i,INT,k,k,k,INT,INT,INT,INT]
    dll.critical_run.restype = i
    return dll


def simulate(rng,c,worlds,*,init=None,times=None,cap=100000000):
    """Positive contrast arms stop at the horizon, others continue to zero."""
    g,k = c.model,c.model.k
    K = integer(c.K,"capacity",2,1<<27)
    n = integer(worlds,"worlds",1,10**6)
    cap = integer(cap,"ceiling",1,10**10)
    cut = integer(c.low,"low cut",0,K-1)
    hurdle = integer(c.hurdle,"entry cut",1,K)
    t = np.asarray(c.times if times is None else times)
    if (t.ndim!=1 or not len(t) or t.dtype.kind not in "iu" or t[0]<1 or t[-1]>cap
        or np.any(t[1:]<=t[:-1]) or n*(len(t)+len(EVENTS))*2*k>80_000_000):
        raise ValueError("invalid dates or size")
    t = np.ascontiguousarray(t,dtype=np.int64)
    x = np.full((2,k),c.per) if init is None else np.asarray(init)
    if (x.shape!=(2,k) or x.dtype.kind not in "iu" or np.any(x<0) or np.any(x>K)
        or np.any(x.sum(1)>K) or x[0].sum()<=cut):
        raise ValueError("invalid initial state")
    x = np.ascontiguousarray(x,dtype=np.int64)
    p = np.array([*g.rule.delivered()[0,[g.rule.d,0]].ravel(),g.service.retry,c.level,*c.crossing])
    if p.shape!=(11,) or not np.all(np.isfinite(p)):
        raise ValueError("invalid thresholds")
    out = np.empty((n,len(t),2,k),np.int64)
    hits = np.empty((n,len(EVENTS)),np.int64)
    snaps = np.empty((n,len(EVENTS),2,k),np.int64)
    first = np.empty((n,len(FIRST)),np.int64)
    with rng.bit_generator.lock:
        err = library().critical_run(rng.bit_generator.ctypes.bit_generator,GRAPHS.index(g.name),
                                     K,p,n,x,len(t),t,cut,hurdle,cap,out,hits,snaps,first)
    if err==2:
        raise TimeoutError("continuation passed safety limit")
    if err:
        raise ArithmeticError(f"critical graph simulation error {err}")
    active = out[:,:,0].sum(-1)
    low,end = hits[:,0,None],hits[:,1,None]
    if (np.any(out<0) or np.any(out.sum(-1)>K) or np.any(out[:,:,0]>2*out[:,:,1])
        or np.any(np.diff((out[:,:,0]>0).astype(int),axis=1)>0)
        or np.any((active==0)!=((end>=0)&(end<=t)))
        or np.any((active<=cut)&((low<0)|(low>t))) or np.any(hits==0)
        or np.any((end>=0)&((end<low)|(low<0))) or np.any(snaps[hits<0])
        or (not g.modes and (np.any(end<0) or np.any(hits[:,2:]!=-1)))
        or (g.modes and np.any(hits>t[-1]))):
        raise ArithmeticError("event, label or accounting error")
    return out,hits,snaps,first
