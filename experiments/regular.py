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

ARMS = ("natural","floor","members","blocks","balanced","flat")
FIELDS = ("time","previous","current","pairs","visible","viable","active")


@lru_cache
def library():
    path = Path(__file__).with_suffix(".cpp")
    headers = [path.with_name(h) for h in ("allocation.hpp","blind.hpp","relabel.hpp","regular_contacts.hpp")]
    dll = ct.CDLL(str(build_numpy_kernel(path,"regular",headers=headers)))
    i,n = ct.c_int,ct.c_int64
    dll.regular_run.argtypes = [ct.c_void_p,i,n,DENSE,i,INT,i,INT,INT,INT,INT,i,INT]
    dll.regular_run.restype = i
    dll.reassign_labels.argtypes = [ct.c_void_p,i,INT,i,INT]
    dll.reassign_labels.restype = i
    return dll


def simulate(rng,rule,K,kind,initial,worlds,times,*,arm="natural",audit=False):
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
    moved = np.empty((n,len(t),2),np.int64)
    index = ARMS.index(arm)
    if index and kind!="squares":
        raise ValueError("relabeling defined only for squares")
    with rng.bit_generator.lock:
        err = library().regular_run(rng.bit_generator.ctypes.bit_generator,access,K,p,n,v,
                                    len(t),t,raw,ids,events,index,moved)
    if err:
        raise ArithmeticError(f"regular graph sampler error {err}")
    d = {key:raw[...,i] for i,key in enumerate(FIELDS)}
    if (np.any(d["time"]!=t) or np.any(d["active"]!=ids[:,:,0].sum(-1))
        or np.any(d["current"]!=ids[:,:,1].sum(-1)) or np.any(ids<0)
        or (not index and np.any((ids[:,:,1]==0)&(ids[:,:,0]>0))) or np.any(d["visible"]>d["pairs"])
        or (not index and np.any(ids[:,:,0]>2*ids[:,:,1])) or np.any(d["active"]>K)
        or np.any((d["active"]==0)!=((events[:,1,None]>=0)&(events[:,1,None]<=t)))):
        raise ArithmeticError("label, passage or capacity failure")
    if (np.any(moved[:,:,0]>moved[:,:,1]) or np.any(np.diff(moved,axis=1)<0)
        or np.any(moved<0) or np.any(moved[:,:,1]>K*t)):
        raise ArithmeticError("population or intervention accounting")
    if audit:
        return raw,ids,events,moved
    return raw,ids,events


def reassign(rng,arm,input):
    """Independent relabeling, one input vector per row. No visit or update."""
    x = np.asarray(input)
    if (x.ndim!=2 or x.shape[1]!=SIZE or x.dtype.kind not in "iu" or not 0<len(x)<=10**6
        or np.any(x<0) or np.any(x>1<<27) or np.any(x.sum(1)>1<<27)):
        raise ValueError("invalid rows of counts")
    x = np.ascontiguousarray(x,dtype=np.int64)
    out = np.empty_like(x)
    with rng.bit_generator.lock:
        err = library().reassign_labels(rng.bit_generator.ctypes.bit_generator,
                                        ARMS.index(arm),x,len(x),out)
    if err or np.any(out<0) or np.any(out.sum(1)!=x.sum(1)):
        raise ArithmeticError("reassignment failed")
    return out
