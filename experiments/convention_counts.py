"""Compile and call the fast binary census kernel. Uses NumPy's own RNG routines."""
from __future__ import annotations

import ctypes as ct
from functools import lru_cache
import os
from pathlib import Path
import subprocess
import sysconfig
import tempfile

import numpy as np

from genesis.conventions import Convention
from genesis.finite import integer

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT/".build"/"conventions"
DENSE = np.ctypeslib.ndpointer(np.float64, flags=("C_CONTIGUOUS", "ALIGNED"))
INT = np.ctypeslib.ndpointer(np.int64, flags=("C_CONTIGUOUS", "ALIGNED"))
ABI = f"{np.__version__}-{sysconfig.get_config_var('SOABI')}"
TARGET = OUT / f"counts-{ABI}.so"
SOURCE = Path(__file__).with_suffix(".cpp")


def compile_kernel(rebuild=False):
    OUT.mkdir(exist_ok=True, parents=True)
    if rebuild or not TARGET.exists() or TARGET.stat().st_mtime_ns < SOURCE.stat().st_mtime_ns:
        numpy = Path(np.get_include())
        with tempfile.TemporaryDirectory(dir=OUT) as tmp:
            temp = Path(tmp)/"counts.so"
            cmd = [os.environ.get("CXX", "c++"), "-O3", "-std=c++17", "-fPIC", "-shared",
                   "-Wall", "-Wextra", "-I"+sysconfig.get_paths()["include"], "-I"+str(numpy),
                   str(SOURCE), str(numpy.parent.parent/"random/lib/libnpyrandom.a"),
                   str(numpy.parent/"lib/libnpymath.a"), "-o", str(temp)]
            subprocess.run(cmd, check=True)
            os.replace(temp, TARGET)
    return TARGET


@lru_cache(maxsize=1)
def kernel():
    lib = ct.CDLL(str(compile_kernel()))
    first = [ct.c_void_p, ct.c_int64, DENSE, ct.c_double, ct.c_double, ct.c_int64]
    lib.transition.argtypes = first+[INT]
    lib.histories.argtypes = first+[ct.c_int, DENSE, ct.c_int, ct.c_int, INT, ct.c_int, INT, INT]
    lib.continue_paths.argtypes = first+[INT, ct.c_int, INT, ct.c_int, ct.c_int, INT]
    lib.lifetime.argtypes = first+[INT, ct.c_int, INT, INT, INT]
    lib.allocation_test.argtypes = [ct.c_void_p,ct.c_int64,ct.c_int64,ct.c_int64,INT]
    for method in (lib.transition, lib.histories, lib.continue_paths, lib.lifetime, lib.allocation_test):
        method.restype = ct.c_int
    return lib


def setup(rng, rule: Convention, capacity, worlds, mode):
    integer(capacity, "capacity", 1, 1 << 27)
    integer(worlds, "histories", 1, 10**7)
    if rule.d != 2:
        raise ValueError("count kernel restricted to binary cases")
    p = rule.delivered(mode)
    both = p[..., 2]
    one = p[..., 1]/(1-both)
    return [rng.bit_generator.ctypes.bit_generator, capacity,
            np.stack([both, np.minimum(one, 1.)], axis=-1), rule.local, rule.change, worlds]


def transition(rng, rule, capacity, counts, mode="normal"):
    x = np.array(counts, copy=True, order="C")
    if x.dtype.kind not in "iu" or x.shape[1:] != (2, 2, 3):
        raise ValueError("expected integer batch of 12-state censuses")
    args = setup(rng, rule, capacity, len(x), mode)
    out = x.astype(np.int64, copy=False)
    with rng.bit_generator.lock:
        error = kernel().transition(*args, out)
    if error:
        raise ArithmeticError(f"invalid transition, status {error}")
    return out


def histories(rng, rule, capacity, worlds, horizon, thresholds, checkpoints=(),
              stop=True, mode="normal", after=0):
    integer(horizon, "horizon", 1, 10**6)
    args = setup(rng, rule, capacity, worlds, mode)
    cuts = np.ascontiguousarray(thresholds, dtype=np.float64)
    if cuts.shape != (3, 2) or not np.all((cuts > 0) & (cuts <= 1)):
        raise ValueError("expect three pairs of positive thresholds")
    times = np.ascontiguousarray(checkpoints, dtype=np.int64)
    integer(after, "offset", 0, 10**6)
    slots = len(times)+int(after > 0)
    if times.ndim != 1 or slots*worlds > 2*10**7:
        raise ValueError("invalid checkpoint list or too many snapshots")
    summary = np.empty((worlds, 11), dtype=np.int64)
    traces = np.zeros((worlds, slots, 14), dtype=np.int64)
    with rng.bit_generator.lock:
        error = kernel().histories(*args, horizon, cuts, int(bool(stop)), len(times),
                                   times, after, summary, traces)
    if error:
        raise ArithmeticError(f"invalid count simulation, status {error}")
    return summary, traces

def continuation(rng, rule, capacity, counts, times, mode="normal",
                 shuffle=False, placement="matching"):
    """Output axes batch, checkpoint, writer, reader, prior mark."""
    x = np.asarray(counts)
    if x.dtype.kind not in "iu" or x.shape[1:] != (2, 2, 3):
        raise ValueError("expected integer batch of 12-state censuses")
    initial = np.ascontiguousarray(x, dtype=np.int64)
    args = setup(rng, rule, capacity, len(initial), mode)
    if placement not in ("matching", "collision") or not isinstance(shuffle, bool):
        raise ValueError("invalid routing controls")
    schedule = np.asarray(times)
    if schedule.dtype.kind not in "iu" or schedule.ndim != 1 or not 1 <= schedule.size <= 10**6:
        raise ValueError("need integer checkpoints")
    schedule = np.ascontiguousarray(schedule, dtype=np.int64)
    if (np.any(np.diff(schedule)<=0) or schedule[0] < 0 or schedule[-1]>10**7 or
            len(schedule)*len(initial)>10**7):
        raise ValueError("invalid or excessive checkpoint list")
    out = np.empty((len(initial), len(schedule), 2, 2, 3), dtype=np.int64)
    with rng.bit_generator.lock:
        error = kernel().continue_paths(*args, initial, len(schedule), schedule, int(shuffle),
                                        int(placement == "collision"), out)
    if error:
        raise ArithmeticError(f"invalid batch, status {error}")
    return out


def covered(rng, proposals, places, trials):
    """Sample distinct recipients under independent offers."""
    integer(proposals,"proposals",0,1<<28)
    integer(places,"places",0,1<<27)
    integer(trials,"trials",1,10**7)
    result = np.empty(trials,dtype=np.int64)
    with rng.bit_generator.lock:
        error = kernel().allocation_test(rng.bit_generator.ctypes.bit_generator,
                                         trials, proposals, places, result)
    if error:
        raise ArithmeticError(f"invalid assignment, status {error}")
    return result


def critical_lifetime(rng, rule, capacity, counts, times=()):
    """Critical independent offers. Returns all absorption times, no censoring."""
    x = np.asarray(counts)
    if x.dtype.kind not in "iu" or x.shape[1:] != (2, 2, 3):
        raise ValueError("expected integer batch of 12-state censuses")
    initial = np.ascontiguousarray(x, dtype=np.int64)
    args = setup(rng, rule, capacity, len(initial), "normal")
    schedule = np.asarray(times)
    if (schedule.size and schedule.dtype.kind not in "iu" or schedule.ndim!=1 or
            len(schedule)*len(x)>10**7):
        raise ValueError("invalid check times")
    schedule = np.ascontiguousarray(schedule,dtype=np.int64)
    duration = np.empty(len(x), dtype=np.int64)
    result = np.zeros((len(x),len(schedule),2,2,3),dtype=np.int64)
    with rng.bit_generator.lock:
        error = kernel().lifetime(*args, initial, len(schedule), schedule, duration, result)
    if error:
        raise ArithmeticError(f"absorption engine, status {error}")
    return duration,result
