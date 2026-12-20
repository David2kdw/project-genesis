"""D2g. Compare three estimators of small risk differences in finite archives."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from math import sqrt
from statistics import NormalDist

import numpy as np

from .common import table
from .epoch_grid import Grid,compile_grid
from .epoch_paths import sample,BATCH,OUT

SEEDS = {0.01:59200000,.125:59200001}
CHUNKS = 512


def full_mean(y,age,s):
    center = y.mean(axis=-1)
    mask = age>0
    n = y.shape[-1]
    p = mask.mean(axis=-1)
    sum_y = ((y-center[:,None])*mask).sum(axis=-1)
    return center-p*sum_y/(n*p*(1-p)+s/2)


def calculate(job):
    path,s,i = job
    seed = np.random.SeedSequence(SEEDS[s],spawn_key=(i,))
    target,_,age,y,(noisy,erased) = sample(np.random.default_rng(seed),BATCH,32,s,16.)
    grid = Grid(path)
    n,vn,_ = grid(y,noisy,s)
    e,ve,_ = grid(y,erased,s)
    combined = np.where(erased==0,noisy,erased)
    p,vp,_ = grid(y,combined,s)
    t = full_mean(y,age,s)
    def contrast(reference):
        return (e-reference)**2-(n-reference)**2
    return np.stack((vn,ve,vp,ve-vn,contrast(p),contrast(t),contrast(target)))


def summarize(data,s):
    vn,ve,vp,var,p,t,raw = data
    for label,z in zip(("noisy","erased","joint","variance","pooled","full","realized",
                        "variance_minus_pooled","full_minus_pooled","realized_minus_full"),
                       (*data,var-p,t-p,raw-t),strict=True):
        size = len(z)
        avg = z.mean()
        residual = z-avg
        se = z.std(ddof=1)/sqrt(size)
        margin = NormalDist().inv_cdf(.9875)*se
        # Fraction of the empirical sum of squares from the largest 0.1%.
        k = int(np.ceil(.001*size))
        frac = np.partition(residual**2,-k)[-k:].sum()/np.dot(residual,residual)
        yield dict(noise=s,m=32,total_bits=16,seed=SEEDS[s],n=size,estimate=label,
                   mean=avg,se=se,low=avg-margin,high=avg+margin,
                   min=z.min(),max=z.max(),top_variance=frac,
                   max_shift=abs(residual).max()/(size-1))


def main():
    params = argparse.ArgumentParser(description=__doc__)
    params.add_argument("--workers",type=int,default=1)
    args = params.parse_args()
    path = compile_grid()
    rows = []
    blocks = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for s in SEEDS:
            outcomes = []
            jobs = [(path,s,i) for i in range(CHUNKS)]
            for j,sample_out in enumerate(pool.map(calculate,jobs)):
                outcomes.append(sample_out)
                if j%64==63:
                    print(s,j+1,"of",CHUNKS,flush=True)
            all_cases = np.concatenate(outcomes,axis=-1)
            rows.extend(summarize(all_cases,s))
            for i,b in enumerate(outcomes):
                blocks.append(dict(noise=s,block=i,n=b.shape[1],variance=b[3].mean(),
                                   pooled=b[4].mean(),full=b[5].mean(),realized=b[6].mean()))
    table(OUT/"joint.csv",rows)
    table(OUT/"joint_blocks.csv",blocks)


if __name__=="__main__":
    main()
