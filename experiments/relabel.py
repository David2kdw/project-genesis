"""H3e. Change square labels after each update. Sample independent histories."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import monotonic

import numpy as np

from genesis.randomness import stream
from .common import read
from .regular import library,simulate,FIELDS,ARMS
from .regular_plan import design as regular_design,Cell

OUT = Path("results/relabel")


def design():
    v = read("configs/relabel.json")
    if tuple(v["arms"])!=ARMS or v["n"]%v["block"]:
        raise ValueError("arms or count")
    v["rule"] = regular_design()[0]["rule"]
    return v


def block(job):
    cfg,K,arm,i = job
    n = cfg["block"]
    rng = stream(cfg["seed"],"relabel",str(K),arm,str(i))
    x = Cell("squares",K,"zero",n).initial()
    return simulate(rng,cfg["rule"],K,"squares",x,n,cfg["time"],arm=arm,audit=True)


def name(K,arm):
    return f"{arm}_{K}"


def run(workers):
    cfg = design()
    library()
    out = dict(fields=FIELDS,times=cfg["time"])
    start = monotonic()
    with ProcessPoolExecutor(workers) as pp:
        for K in cfg["K"]:
            for arm in cfg["arms"]:
                tasks = [(cfg,K,arm,i) for i in range(0,cfg["n"],cfg["block"])]
                result = list(pp.map(block,tasks))
                for key,v in zip(("raw","labels","events","moves"),zip(*result),strict=True):
                    x = np.concatenate(v)
                    if len(x)!=cfg["n"] or x.max()>=2**31:
                        raise ArithmeticError("count/size")
                    out[name(K,arm)+"_"+key] = x.astype(np.int32)
                print(K,arm,round(monotonic()-start,1),flush=True)
    OUT.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(OUT/"paths.npz",**out)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    run(p.parse_args().workers)
