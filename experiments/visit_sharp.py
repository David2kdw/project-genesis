"""I4k finite-budget simulations and checks on hard-budget estimates."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import ctypes as ct
from functools import cache
from pathlib import Path

import numpy as np

from genesis.centered import C, Z2, METHODS, FIXED, sizes
from genesis.finite import integer
from genesis.horizons import plan, power
from genesis.randomness import stream
from genesis.records import probability
from .common import table
from .numpy_kernel import build_numpy_kernel, DENSE, INT

OUT = Path("results/visit_sharp")
SEED = 139831
SURVEYS = METHODS + ("nested", "return")
FAMILIES = ("uniform", "periodic", "renewal", "once", "mixed")
BUDGETS = (128, 2048, 32768)
REPS = 4096
COLUMNS = ("credit", "visits", "fields", "discarded")
# D of I4i stays at 1 on these budgets. Include a distinct,
# deliberately longer follow-up for sensitivity.
TRIALS = SURVEYS + ("wait4",)


def choices(method):
    return ("wait", 4, 4) if method=="wait4" else (method, None, None)


@cache
def library():
    path = build_numpy_kernel(Path(__file__).with_suffix(".cpp"),"visit_sharp")
    lib = ct.CDLL(str(path))
    i,d,v = ct.c_int,ct.c_double,ct.c_void_p
    lib.survey.argtypes = [v,v,i,i,d,i,i,i,i,i,i,i,d,d,i,INT,i,DENSE]
    lib.survey.restype = i
    return lib


@cache
def original(b):
    return plan(power(b,1.))


def key(family,method,b,p):
    return f"{family}_{method}_{b}_{p:g}"


def run(family,method,b,p,reps=REPS,seed=SEED):
    family_id = FAMILIES.index(family)
    label = key(family,method,b,p)
    mode,k,d = choices(method)
    mode_id = SURVEYS.index(mode)
    b = integer(b,"budget",4,10**7)
    reps = integer(reps,"repetitions",1,10**6)
    p = probability(p)
    s = sizes(b,k,d)
    tokens = np.ones(1,np.int64)
    depth = 1
    if mode in ("nested","return"):
        h = original(b)
        depth = h.cap if mode=="return" else h.J
        tokens = h.counts
        if depth==0 or len(tokens)==0:
            raise ValueError("no fields")
    a = stream(seed,label,"design")
    z = stream(seed,label,"signals")
    out = np.empty((reps,len(COLUMNS)))
    with a.bit_generator.lock,z.bit_generator.lock:
        result = library().survey(a.bit_generator.ctypes.bit_generator,
                 z.bit_generator.ctypes.bit_generator,family_id,mode_id,p,
                 b,s.cap,s.longest,s.radius,s.starts,s.waits,s.rounds,
                 Z2,C,depth,tokens,reps,out)
    if result:
        raise ArithmeticError("native survey failed")
    u,c,n,w = out.T
    if (not np.isfinite(out).all() or np.any(out<0) or np.any(c>b)
            or np.any(n<1) or np.any(n+w>c)
            or (mode in ("block","single","wait","recycle") and np.any(c!=b))
            or (mode in FIXED and np.any(w!=0))):
        raise ArithmeticError("inconsistent costs")
    return out


def describe(family,method,b,p,v):
    mode,k,d = choices(method)
    s = sizes(b,k,d)
    raw,paid,n,w = v.T
    z = np.minimum(1.,raw)
    admissible = (mode in ("fixed","recycle","nested")
        or family=="uniform" or
        (family in ("periodic","renewal") and mode not in ("count","wait")))
    q = dict(family=family,method=method,budget=b,fraction=p,admissible=int(admissible),
             reps=len(raw),starts=(s.starts if mode in ("block","wait") else ""),
             waits=(s.waits if mode=="wait" else ""))
    for name,x in dict(estimate=z,bias=z-p,mse=(z-p)**2,visits=paid,fields=n,
                       discarded=w,high=raw>=1.).items():
        q[name] = x.mean()
        q[name+"_se"] = x.std(ddof=1)/np.sqrt(len(x))
    q["max_visits"] = paid.max()
    q["min_fields"] = n.min()
    return q


def job(params):
    data = run(*params)
    return key(*params),data,describe(*params,data)


def main(workers):
    library()
    experiments = [(family,m,b,p) for b in BUDGETS for p in (.4,.5,.95)
                   for family in (FAMILIES if p==.4 else FAMILIES[:3]) for m in TRIALS]
    results = []
    archive = dict(columns=COLUMNS)
    with ProcessPoolExecutor(workers) as pool:
        for i,(name,v,q) in enumerate(pool.map(job,experiments),1):
            archive[name] = v
            results.append(q)
            if i%10==0:
                print(i,len(experiments),name,flush=True)
    table(OUT/"performance.csv",results)
    np.savez_compressed(OUT/"surveys.npz",**archive)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=1)
    main(parser.parse_args().workers)
