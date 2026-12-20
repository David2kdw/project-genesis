"""H2. Finite simulation and sequential aggregate observation."""
from __future__ import annotations

import ctypes as ct
from functools import lru_cache
from pathlib import Path

import numpy as np

from genesis.audience import Audience
from genesis.finite import integer
from .numpy_kernel import build_numpy_kernel, DENSE, INT

COLUMNS = ("time","previous","current","within","across","viable","first","retries",
           "second","winners","alive","minimum","contrast","lag","mean_lag","weight",
           "sum_ticket","sum_people","sum_raw","bias")


@lru_cache
def library():
    src = Path(__file__)
    dll = ct.CDLL(str(build_numpy_kernel(src.with_suffix(".cpp"),"audience",
                                      headers=[src.with_name(h) for h in
                                               ("allocation.hpp","blind.hpp")])))
    i,n = ct.c_int,ct.c_int64
    dll.audience_run.argtypes = [ct.c_void_p,i,n,i,DENSE,INT,INT,i,INT,DENSE,INT]
    dll.audience_run.restype = i
    return dll


def initial(model,K,x):
    if x is None:
        return model.initial(K)
    a = np.asarray(x)
    if (a.shape!=(model.k,) or a.dtype.kind not in "iu" or
            (a<0).any() or (a>K).any() or a.sum()>K):
        raise ValueError("invalid initial counts")
    return np.ascontiguousarray(a,dtype=np.int64)


def simulate(rng,m: Audience,K,worlds,times,*,current=None,previous=None,observer=None,
             scores=True):
    """All labels use the same offset. Return the census and active counts by label.

    Initial vectors are absolute counts. Omission independently implies a
    balanced high density. Dates 1..T denote updates *ending* on that date.
    Use observer to evaluate both laws under the same scoring rule. For cases
    without an interior branch pass initial counts explicitly and scores=False.
    """
    k = m.k
    K = integer(K,"capacity",k,1<<27)
    worlds = integer(worlds,"replicates",1,10**6)
    x,w = (initial(m,K,v) for v in (current,previous))
    t = np.asarray(times)
    if (t.ndim!=1 or not t.size or t.dtype.kind not in "iu" or
            t[0]<=0 or t[-1]>10**7 or (t[1:]<=t[:-1]).any()
            or t.size*worlds*(len(COLUMNS)+k)>80_000_000):
        raise ValueError("invalid or excessive observation schedule")
    t = np.ascontiguousarray(t,dtype=np.int64)
    if observer is None:
        observer = m
    if m.as_neutral()!=observer.as_neutral() or (m!=observer and m.delta!=0.):
        raise ValueError("observer must be the specified alternative with this null")
    if scores:
        c = observer.constants()
    discount = c["r"]**-2 if scores and observer.delta>0. else 1.
    p = m.rule
    deliver = p.delivered()
    params = np.array([m.a,m.b,p.base,p.same,p.success**2*p.reset*(1-p.setting),
                       m.visibility,np.clip(m.home,0.,1.),np.clip(m.other,0.,1.),
                       m.service.retry,discount,*deliver[0,-1],*deliver[0,0]])
    out = np.empty((worlds,len(t),len(COLUMNS)))
    by_label = np.empty((worlds,len(t),k),dtype=np.int64)
    with rng.bit_generator.lock:
        err = library().audience_run(rng.bit_generator.ctypes.bit_generator,k,K,worlds,params,
                                     x,w,len(t),t,out,by_label)
    if err:
        raise ArithmeticError(f"audience engine status {err}")
    data = {name:out[...,i] for i,name in enumerate(COLUMNS)}
    if (not np.isfinite(out).all() or np.any(by_label.sum(-1)!=data["winners"]) or
            np.any(data["time"]!=t) or np.any(data["alive"]!=(by_label>0).sum(-1))):
        raise ArithmeticError("invalid sample")
    if scores:
        data["ticket"] = data["sum_ticket"]/np.sqrt(K*c["V"]*data["weight"])
        for key in ("people","raw"):
            data[key] = data["sum_"+key]/np.sqrt(K*c["U"]*data["weight"])
    return data,by_label
