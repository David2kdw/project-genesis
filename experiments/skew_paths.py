"""D2h. Simulation of fixed and vanishing age imbalance on the same innovations."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from math import sqrt

import numpy as np

from .common import table
from .epoch_paths import OUT
from .skew import third_score,projected,oracle,sampler,observed

START = 60580000
SIZES = (64,512,4096,32768)
NOISE = (.125,1.)
N = 16384
BATCH = 128


def generate(job):
    i,j = job
    m = SIZES[i]
    rng = np.random.default_rng(np.random.SeedSequence(START+i,spawn_key=(j,)))
    base = sampler(rng,BATCH,m)
    out = {}
    for s in NOISE:
        for regime,param in (("fixed",-.4),("fixed",.4),("balanced",0.),("local",1.),("local",4.)):
            a = param/sqrt(m) if regime=="local" else param
            y,target,mu,radius = observed(base,a,s)
            mean = y.mean(axis=-1)
            data = {"linear":(mean-target)**2,"u":radius**2}
            if regime=="fixed":
                correct,unsigned,reverse = third_score(y,a,s)
                better,risk = oracle(y,mu,radius,a,s)
                data.update(estimate=(correct-target)**2, unsigned=(unsigned-target)**2,
                            reversed=(reverse-target)**2,oracle=(better-target)**2,ideal=risk)
                eta = (2/3)*a*a*(1-a*a)**2
                data["local_gap"] = (m*eta*(radius**2/s)**3<=1)
            elif regime=="local":
                corrected,naive = projected(y,a,s)
                known,_,_ = third_score(y,a,s)
                data.update(estimate=(corrected-target)**2,naive=(naive-target)**2,
                            third=(known-target)**2)
            else:
                data.update(estimate=data["linear"])
            out[s,regime,param] = data
    return out


def summarize(i,data):
    m = SIZES[i]
    for s,regime,param in data[0]:
        a = param/sqrt(m) if regime=="local" else param
        design = dict(m=m,noise=s,regime=regime,param=param,imbalance=a,seed=START+i,n=N)
        sample = [x[s,regime,param] for x in data]
        cases = {k:np.concatenate([x[k] for x in sample]) for k in sample[0]}
        u = cases.pop("u")
        local = cases.pop("local_gap",None)
        reference = cases["estimate"]
        for name,x in cases.items():
            if not np.isfinite(x).all() or len(x)!=N:
                raise ArithmeticError("simulation failed")
            risk = x.mean()
            delta = reference-x
            mse_linear = (1+a)**2/2+(.5*(1-a*a)+s)/m
            yield dict(**design,reader=name,risk=risk,se=x.std(ddof=1)/sqrt(len(x)),
                       scaled=risk*sqrt(m),paired=delta.mean(),paired_se=delta.std(ddof=1)/sqrt(len(x)),
                       max_loss=x.max(),median_loss=np.median(x),gap_mean=u.mean(),
                       near_n=int(local.sum()) if local is not None else "",
                       near_fraction=x[local].sum()/x.sum() if local is not None else "",
                       linear_theory=mse_linear)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    rows = []
    with ProcessPoolExecutor(args.workers) as pool:
        for i,m in enumerate(SIZES):
            data = []
            for k,res in enumerate(pool.map(generate,((i,j) for j in range(N//BATCH)))):
                data.append(res)
                if k%32==31:
                    print(m,k+1,"of",N//BATCH,flush=True)
            rows.extend(summarize(i,data))
    table(OUT/"skew_paths.csv",rows)
