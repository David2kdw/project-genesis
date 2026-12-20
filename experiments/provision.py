"""Unreserved assembly continuations, with restricted exposure or shuffling."""
from __future__ import annotations

import ctypes as ct
from dataclasses import replace
from functools import lru_cache
from pathlib import Path

import numpy as np

from genesis.provision import Users
from genesis.finite import integer
from .numpy_kernel import build_numpy_kernel,DENSE,INT

COLUMNS = ("time","previous","current","pairs","cross","foreign","foreign_matching",
           "matched","incompatible","viable","first","retries","extra","active","complete",
           "origins","aligned","largest","concentration","sum_visible","sum_viable",
           "sum_visits","sum_advantage","sum_work")


@lru_cache
def library():
    src = Path(__file__)
    dll = ct.CDLL(str(build_numpy_kernel(src.with_suffix(".cpp"),"provision",
                           headers=[src.with_name(h) for h in ("allocation.hpp","blind.hpp","provider.hpp")])))
    i,n = ct.c_int,ct.c_int64
    dll.provision_run.argtypes = [ct.c_void_p,i,n,i,INT,DENSE,i,DENSE,INT,INT,i,INT,DENSE,INT]
    dll.provision_run.restype = i
    return dll


def parameters(users: Users):
    r = users.rule
    roles = np.ascontiguousarray(np.c_[users.roles,users.groups()],dtype=np.int64)
    versions = (r,replace(r,success=users.plain))
    d = np.concatenate([p.delivered()[0,[p.d,0,1]].ravel() for p in versions])
    gain = r.reset*(r.same-r.base)
    params = np.array([r.success,users.plain,users.service.retry,gain,-gain/(r.d-1),
                       r.reset*(r.base-r.setting),*d])
    return roles,params


def counts(a,k,K):
    a = np.asarray(a)
    if (a.shape!=(k,) or a.dtype.kind not in "iu" or
            (a<0).any() or (a>K).any() or a.sum()>K):
        raise ValueError("invalid carrier count")
    return np.ascontiguousarray(a,dtype=np.int64)


def simulate(rng,users: Users,K,worlds,times,current,previous,access,*,shuffle=False):
    K = integer(K,"capacity",1,1<<27)
    n = integer(worlds,"worlds",1,10**6)
    k = users.k
    x,y = (counts(a,k,K) for a in (current,previous))
    t = np.asarray(times)
    if (t.ndim!=1 or not len(t) or t.dtype.kind not in "iu" or (t[1:]<=t[:-1]).any()
            or t[0]<=0 or t[-1]>10**6 or n*len(t)*(len(COLUMNS)+k)>64_000_000):
        raise ValueError("invalid schedule or too many observations")
    t = np.ascontiguousarray(t,dtype=np.int64)
    if not isinstance(shuffle,bool):
        raise ValueError("shuffle flag must be boolean")
    V = users.matrix(access)
    labels,params = parameters(users)
    out = np.empty((n,len(t),len(COLUMNS)))
    by = np.empty((n,len(t),k),np.int64)
    with rng.bit_generator.lock:
        err = library().provision_run(rng.bit_generator.ctypes.bit_generator,k,K,n,labels,V,
                                        int(shuffle),params,x,y,len(t),t,out,by)
    if err:
        raise ArithmeticError(f"provision engine reported {err}")
    data = {key:out[...,i] for i,key in enumerate(COLUMNS)}
    if (not np.isfinite(out).all() or (by<0).any() or np.any(by.sum(-1)!=data["active"])
            or np.any(data["time"]!=t) or np.any(data["first"]+data["extra"]!=data["active"])
            or np.any(data["origins"]>data["complete"]) or np.any(data["complete"]>data["active"])
            or np.any(data["largest"]>data["complete"])):
        raise ArithmeticError("provision census inconsistent")
    return data,by
