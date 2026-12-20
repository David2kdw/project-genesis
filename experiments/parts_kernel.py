"""Exact count histories for an arbitrary number of mutual-read parts."""
from __future__ import annotations

import ctypes as ct
from functools import lru_cache
from pathlib import Path

import numpy as np

from genesis.finite import integer
from .numpy_kernel import build_numpy_kernel,INT,DENSE

METRICS = ("now","old","active","square","dot","previous_square","peak")
FIRST = ("usable","viable","first","retry","extra")
DATES = ("low","extinct")


@lru_cache
def library():
    src = Path(__file__).with_suffix(".cpp")
    hdr = tuple(src.with_name(p) for p in ("blind.hpp","allocation.hpp","parts_control.hpp"))
    dll = ct.CDLL(str(build_numpy_kernel(src,"parts_kernel",headers=hdr)))
    i,k,v = ct.c_int,ct.c_int64,ct.c_void_p
    dll.parts_step.argtypes = [v,k,DENSE,i,i,INT,INT,INT]
    dll.parts_run.argtypes = [v,k,DENSE,i,i,k,k,k,i,INT,INT,INT,INT,i,DENSE,DENSE,DENSE]
    dll.parts_step.restype = dll.parts_run.restype = i
    return dll


def params(c):
    return np.array([*c.rule.delivered()[0,[c.rule.d,0]].ravel(),c.service.retry])


def step(rng,c,K,now,old,n):
    h = integer(c.h,"classes",2,10000)
    K = integer(K,"capacity",2,1<<27)
    n = integer(n,"histories",1,10**6)
    x,m = np.asarray(now),np.asarray(old)
    if (n*h>10**7 or any(u.shape!=(h,) or u.dtype.kind not in "iu" or np.any(u<0)
                         or np.any(u>K) or u.sum()>K for u in (x,m))):
        raise ValueError("invalid counts or size")
    y = np.empty((n,4,h),np.int64)
    with rng.bit_generator.lock:
        err = library().parts_step(rng.bit_generator.ctypes.bit_generator,K,params(c),h,n,
                                   np.ascontiguousarray(x,np.int64),np.ascontiguousarray(m,np.int64),y)
    if err:
        raise ArithmeticError("part sampler")
    return y


def simulate(rng,c,n,cap=100000000,*,control=None):
    K = integer(c.K,"capacity",2,1<<27)
    h = integer(c.h,"classes",2,min(K,100000))
    n = integer(n,"histories",1,10**6)
    start = integer(c.init,"initial",1,K)
    low = integer(c.cut,"low",0,start-1)
    cap = integer(cap,"safety limit",1,10**10)
    times = np.asarray(c.dates)
    if (times.ndim!=1 or not len(times) or times.dtype.kind not in "iu"
        or np.any(times[1:]<=times[:-1]) or times[0]<1 or times[-1]>cap or n*len(times)>10**7):
        raise ValueError("invalid dates")
    times = np.ascontiguousarray(times,np.int64)
    hits = np.empty((n,len(DATES)),np.int64)
    y = np.empty((n,len(times),len(METRICS)),np.int64)
    first = np.empty((n,len(FIRST)),np.int64)
    # Validating controls here also protects the raw-pointer native interface.
    info,table = (np.zeros(9),np.zeros(1)) if control is None else control.native(c)
    ctrl = np.empty(n)
    with rng.bit_generator.lock:
        err = library().parts_run(rng.bit_generator.ctypes.bit_generator,K,params(c),h,n,
                                  start,low,cap,len(times),times,hits,y,first,int(control is not None),info,table,ctrl)
    if err==3:
        raise TimeoutError("passage not complete")
    if err:
        raise ArithmeticError("part sampler")
    validate(c,n,hits,y,first)
    return (hits,y,first) if control is None else (hits,y,first,ctrl)


def validate(c,n,hits,y,first):
    if (hits.shape!=(n,len(DATES)) or y.shape!=(n,len(c.dates),len(METRICS))
        or first.shape!=(n,len(FIRST))):
        raise ArithmeticError("missing observations")
    low,end = hits[:,0,None],hits[:,1,None]
    now,old,k,v,w,u,peak = np.moveaxis(y,-1,0)
    seen,V,f,r,e = first.T
    times = np.asarray(c.dates)
    if (np.any(y<0) or np.any(first<0) or np.any(low>end) or np.any(low<1)
        or np.any((now==0)!=(times>=end)) or np.any((old==0)!=(times>end))
        or np.any((now<=c.cut)&(low>times)) or np.any((now>c.cut)&(low==times))
        or np.any(np.diff(k,axis=1)>0) or np.any(k>c.h) or np.any((k>0)!=(now>0))
        or np.any(peak>now) or np.any(peak*k<now) or np.any(now>2*old)
        or np.any(v>peak*now) or np.any(v<peak*peak) or np.any(v<now) or np.any(u<old)
        or np.any(w>peak*old) or np.any(u>old*old) or np.any(now>c.K) or np.any(old>c.K)
        or np.any(seen>c.init) or np.any(V>2*c.init) or np.any(f+r>V)
        or np.any(e>r) or np.any(f+e>c.K) or np.any((f+e<=c.cut)!=(low[:,0]==1))):
        raise ArithmeticError("date, activation or composition error")
