"""New H3c histories. Each seven-arm family shares one prefix."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
from time import monotonic

import numpy as np

from genesis.conventions import Convention
from genesis.randomness import stream
from .common import read
from .diversity import ARMS,EVENTS,FIELDS,library,simulate

RAW = Path("runs/diversity")


def design():
    cfg = read("configs/diversity.json")
    source = read(cfg["source"])
    base = source["starts"][cfg["initial"]]
    cfg["rule"] = Convention(**source["rule"])
    cfg["base"] = base["capacity"]
    cfg["x"] = base["counts"]
    if (tuple(cfg["arms"])!=ARMS or cfg["fork"] not in cfg["times"] or len(cfg["x"])!=20
        or base["offsets"]!=[0]*20 or any(n%cfg["block"] or K%cfg["base"] for K,n in cfg["sizes"])):
        raise ValueError("bad experiment configuration")
    return cfg


def sample(job):
    cfg,K,begin = job
    t = np.array(cfg["times"])
    F = cfg["fork"]
    p = cfg["rule"]
    initial = np.tile(cfg["x"],(cfg["block"],2,1))*(K//cfg["base"])
    def draws(label):
        return stream(cfg["seed"],"diversity",str(K),str(begin),label)
    pre,hits,state = simulate(draws("formation"),p,K,initial,"across",0,t[t<=F])
    post,events,final = zip(*(simulate(draws(a),p,K,state,a,F,t[t>F]) for a in ARMS))
    z = np.stack(events,1)
    z = np.where(hits[:,None,:]>=0,hits[:,None,:],z)
    return pre,state.astype(np.int32),np.stack(post,1),z.astype(np.int32),np.stack(final,1).astype(np.int32)


def run(workers):
    cfg = design()
    library()
    RAW.mkdir(exist_ok=True,parents=True)
    b = cfg["block"]
    tasks = [(cfg,K,i) for K,n in reversed(cfg["sizes"]) for i in range(0,n,b)]
    results = {K:{} for K,_ in cfg["sizes"]}
    sizes = dict(cfg["sizes"])
    start = monotonic()
    with ProcessPoolExecutor(workers) as pool:
        pending = {pool.submit(sample,t):t[1:] for t in tasks}
        for i,f in enumerate(as_completed(pending),1):
            K,offset = pending[f]
            g = results[K]
            g[offset] = f.result()
            if len(g)*b==sizes[K]:
                v,x,w,y,z = (np.concatenate(a) for a in zip(*(g[j] for j in sorted(g))))
                np.savez_compressed(RAW/f"{K}.npz",fields=FIELDS,events=EVENTS,arms=ARMS,
                                    prefix=v,fork=x,census=w,passage=y,final=z)
                results.pop(K)
            if i%8==0 or K not in results:
                print(i,len(tasks),K,round(monotonic()-start,2),flush=True)
    if results:
        raise ArithmeticError("missing simulations")


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    run(p.parse_args().workers)
