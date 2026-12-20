"""Export actual overlapping G layers for transfer experiments."""
from __future__ import annotations

import ctypes as ct
from dataclasses import replace
from functools import lru_cache
from pathlib import Path

import numpy as np

from genesis.assembly import Scheme
from genesis.provision import Users
from genesis.finite import integer
from .assembly import numbers,columns,as_dict
from .numpy_kernel import build_numpy_kernel,INT,DENSE


@lru_cache
def library():
    p = Path(__file__)
    lib = ct.CDLL(str(build_numpy_kernel(p.with_suffix(".cpp"),"checkpoint",
                     headers=[p.with_name("assembly_world.hpp"),p.with_name("allocation.hpp")])))
    i,n = ct.c_int,ct.c_int64
    lib.snapshot.argtypes = [ct.c_void_p,i,n,DENSE,DENSE,n,n,i,INT,i,i,INT,INT,DENSE]
    lib.snapshot.restype = i
    return lib


def collect(rng,m: Scheme,K,freeze,T,worlds,times=(),maxrows=512):
    """Form until freeze, renew to T, export the previous and current users.

    Row columns: writer, reader, route, previous age, previous number, current
    number. Ages start at zero. Missing circuits and unknown route or age use
    -1. Complete labels are distinct even if all attributes coincide.
    """
    K = integer(K,"formation capacity",1,1<<27)
    T = integer(T,"disturbance date",1,10**6)
    freeze = integer(freeze,"freeze",0,T-1)
    worlds = integer(worlds,"histories",1,10**6)
    maxrows = integer(maxrows,"export width",1,2048)
    t = numbers(times,0,T-1)
    if worlds*(len(t)*len(columns(True))+6*maxrows)>64_000_000 or m.loss!=0.:
        raise ValueError("excessive memory or circuit loss")
    params = np.array([m.same,m.setting,m.reset,m.success,m.g,m.local,m.keep,*m.trials(K)])
    size = np.empty(worlds,dtype=np.int64)
    data = np.empty((worlds,maxrows,6),dtype=np.int64)
    track = np.zeros((worlds,len(t),len(columns(True))))
    with rng.bit_generator.lock:
        err = library().snapshot(rng.bit_generator.ctypes.bit_generator,m.d,K,params,m.theta,
                               freeze,T,len(t),t,worlds,maxrows,size,data,track)
    if err:
        raise ArithmeticError(f"checkpoint error {err}")
    path = as_dict(track)
    records = [row[:n].copy() for row,n in zip(data,size)]
    for i,a in enumerate(records):
        j = a[:,2]>=0
        if (np.any(a[:,4:]<0) or (a[:,4:].sum(0)>K).any() or np.any(a[j,3]<T-1-freeze)
                or np.any(a[j,3]>T-2) or np.any(a[:,4]==0)):
            raise ArithmeticError("invalid origin or population transfer")
        if len(t) and t[-1]==T-1:
            if a[:,4].sum()!=path["active"][i,-1] or a[j,4].sum()!=path["complete"][i,-1]:
                raise ArithmeticError("missing previous users")
    return records,path


def transfer(m: Scheme,row):
    """Convert an exported checkpoint to the unreserved intervention family."""
    p = replace(m.operation(True),local=0.)
    if not len(row):
        # Zero counts require one empty carrier class in the simulation API.
        row = np.array([[-1,-1,-1,-1,0,0]])
    users = Users(p,tuple(map(tuple,row[:,:2])),m.success)
    return users,row[:,5],row[:,4]
