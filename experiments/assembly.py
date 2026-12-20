"""Native G1-G3 census, including complete origin labels and read effects."""
from __future__ import annotations

import ctypes as ct
from functools import lru_cache
from pathlib import Path

import numpy as np

from genesis.assembly import Scheme
from genesis.finite import integer
from .numpy_kernel import build_numpy_kernel, DENSE, INT


@lru_cache
def library():
    src = Path(__file__)
    dll = ct.CDLL(str(build_numpy_kernel(src.with_suffix(".cpp"),"assembly",
                                         headers=[src.with_name("allocation.hpp"),
                                                  src.with_name("assembly_world.hpp")])))
    dll.assembly_columns.argtypes = []
    dll.assembly_columns.restype = ct.c_char_p
    dll.assembly_width.argtypes = []
    dll.assembly_width.restype = ct.c_int
    i,n = ct.c_int,ct.c_int64
    dll.simulate_assembly.argtypes = [ct.c_void_p,i,n,i,DENSE,DENSE,i,INT,i,n,i,INT,i,INT,i,i,DENSE]
    dll.simulate_assembly.restype = ct.c_int
    return dll


@lru_cache
def columns(extra=False):
    names = tuple(library().assembly_columns().decode("ascii").split())
    if len(set(names))!=library().assembly_width() or len(set(names))!=len(names):
        raise ArithmeticError("width of output record")
    return names if extra else names[:names.index("later_origins")]


def as_dict(array):
    names = columns(extra=array.shape[-1]!=len(columns()))
    if array.shape[-1]!=len(names):
        raise ValueError("incorrect column count")
    return {key:array[...,i] for i,key in enumerate(names)}


def numbers(x,start,end):
    z = np.asarray(x)
    if (z.ndim!=1 or (len(z) and z.dtype.kind not in "iu") or
            (z<start).any() or (z>end).any() or (z[1:]<=z[:-1]).any()):
        raise ValueError("need strictly increasing integers in range")
    return np.ascontiguousarray(z,dtype=np.int64)


def simulate(rng,rule: Scheme,K,worlds,deadline,*,thresholds=(),times=(),
             initial=None,placement="matching",halt=True,wait_for_times=False,
             freeze=False,extra=False):
    """Rows are first hits in order, scheduled censuses and final census.

    With wait_for_times a final hit only stops after every scheduled census.
    With freeze, all acquisitions stop on reaching the first threshold.
    With extra, also classify uninterrupted origins founded after that hit.
    Ages count renewals since acquisition. An early_offset of zero indicates
    no unanimous earlier group, otherwise it encodes the common offset plus one.
    Unobserved slots have time -1. Empty positions in the initial census
    receive no arrivals. Optional initial rows are w,r,mark class,count. Missing
    offsets are -1. The mark classes are blank (0), matched (1), incompatible
    (2). A row with both circuits is one initial complete origin, regardless of
    its multiplicity. Initial marks have no complete origin attached.
    """
    K = integer(K,"capacity",1,1<<27)
    worlds = integer(worlds,"trials",1,10**6)
    deadline = integer(deadline,"deadline",0,10**6)
    if (placement not in ("matching","collision") or not isinstance(halt,bool)
            or not isinstance(wait_for_times,bool)):
        raise ValueError("unsupported run flags")
    levels = numbers(thresholds,1,K)
    checks = numbers(times,0,deadline)
    if not isinstance(extra,bool) or not isinstance(freeze,bool) or (freeze and not len(levels)):
        raise ValueError("invalid acquisition intervention")
    if initial is None:
        initial = [[-1,-1,0,K]]
    init = np.asarray(initial)
    if (init.ndim!=2 or init.shape[1]!=4 or init.dtype.kind not in "iu" or
            len(init)>10**6 or (init[:,:2]<-1).any() or (init[:,:2]>=rule.d).any() or
            (init[:,2]<0).any() or (init[:,2]>2).any() or
            np.any((init[:,1]<0)&(init[:,2]!=0)) or (init[:,3]<0).any() or
            (init[:,3]>K).any() or init[:,3].sum()>K):
        raise ValueError("invalid initial census")
    init = np.ascontiguousarray(init,dtype=np.int64)
    slots = len(levels)+len(checks)+1
    if slots*worlds>5*10**6:
        raise ValueError("excessive output")
    params = np.array([rule.same,rule.setting,rule.reset,rule.success,rule.g,rule.local,
                       rule.keep,*rule.trials(K)],dtype=float)
    out = np.zeros((worlds,slots,len(columns(True))))
    out[:,:,0] = -1.
    with rng.bit_generator.lock:
        err = library().simulate_assembly(rng.bit_generator.ctypes.bit_generator,rule.d,K,
            int(placement=="collision"),params,rule.theta,len(init),init,worlds,deadline,
            len(levels),levels,len(checks),checks,int(halt)*(1+int(wait_for_times)),int(freeze),out)
    if err:
        raise ArithmeticError(f"assembly engine status {err}")
    data = as_dict(out)
    if (np.any(out[:,-1,0]<0) or np.any(data["positive"]+data["negative"]>data["cross"])
            or np.any(data["other_valid"]<0) or np.any(data["aligned"]>data["complete"])
            or np.any(data["active"]!=data["bare"]+data["reader"]+
                       data["writer"]+data["complete"])):
        raise ArithmeticError("census/observation mismatch")
    return out if extra else out[:,:,:len(columns())]
