"""F5a. Finite absorption times under the frozen critical designs."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from math import sqrt
from time import monotonic

import numpy as np

from genesis.offer_time import boundary
from genesis.randomness import stream
from .offer_forecast import PATH, CONFIG, specifications
from .common import read
from .convention_counts import compile_kernel, critical_lifetime

BLOCK = 64
CHECKS = np.array([0,1,2,5,10,15,20,30,40,60], dtype=np.int64)


def key(spec):
    arm,error,opening,power,_ = spec
    return f"{arm}_{int(round(error*1000000))}_{opening}_{power}"


def simulate(job):
    seed,spec,offset = job
    arm,error,opening,power,n = spec
    K = 1 << power
    H = round(sqrt(K))
    if H**2 != K:
        raise ValueError("need even powers")
    rule = boundary(error)
    initial = K if arm=="main" else H
    trials = min(n-offset,BLOCK)
    rng = stream(seed,"critical-times",key(spec),str(offset))
    x = np.zeros((trials,2,2,3),dtype=np.int64)
    if opening=="fair":
        x[:,:,:,2] = rng.multinomial(initial,[.25]*4,size=trials).reshape(trials,2,2)
    else:
        x[:,0,int(opening=="opposed"),2] = initial
    duration,trace = critical_lifetime(rng,rule,K,x,H*CHECKS)
    counts = trace.sum((2,3,4))
    if not np.all((duration[:,None]>H*CHECKS)==(counts>0)) or np.any(counts>K):
        raise ArithmeticError("invalid censoring")
    if not np.array_equal(trace[:,0],x):
        raise ArithmeticError("invalid launch")
    return duration,trace.astype(np.int32)


def run(workers):
    start = monotonic()
    compile_kernel()
    seed = read(CONFIG)["seed"]
    specs = list(specifications())
    jobs = [(seed,spec,j) for spec in specs for j in range(0,spec[-1],BLOCK)]
    jobs.sort(key=lambda j:-(2**(j[1][3]/2))*(1 if j[1][0]=="main" else .2))
    draws = {spec:dict() for spec in specs}
    pending = set(specs)
    PATH.mkdir(parents=True,exist_ok=True)
    with ProcessPoolExecutor(workers) as pool:
        futures = {pool.submit(simulate,job):job for job in jobs}
        for i,future in enumerate(as_completed(futures)):
            _,spec,j = futures[future]
            draws[spec][j] = future.result()
            if len(draws[spec])*BLOCK>=spec[-1]:
                batches = [draws[spec][o] for o in sorted(draws[spec])]
                duration,trace = (np.concatenate(parts,axis=0) for parts in zip(*batches))
                if len(duration)!=spec[-1]:
                    raise ArithmeticError("incomplete experiment")
                np.savez_compressed(PATH/(key(spec)+".npz"),duration=duration,
                                    checks=CHECKS,census=trace)
                pending.remove(spec)
                print(key(spec), i+1, len(jobs), round(monotonic()-start,1),flush=True)
    if pending:
        raise ArithmeticError("missing jobs")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=1)
    run(parser.parse_args().workers)
