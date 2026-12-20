"""Direct paired simulation of the D2i finite risk formulae, no aggregated draws."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from math import sqrt

import numpy as np

from .common import table
from .rare import OUT,curve

N = 32768
START = 62810000


def read(y,sel):
    return np.sum(y*sel,axis=-1)


def loss(total,selected,count,target,m,s):
    new = selected/np.maximum(1,count)
    rest = (total-selected)/np.maximum(1,m-count)
    w = np.where(count==m,1.,2*count/(s+2*count))
    return (w*new+(1-w)*rest-target)**2


def draw(rng,m,p,k,s,rate,batch):
    age = rng.random((batch,m))<p
    target = 1.25-rng.normal(scale=sqrt(2),size=batch)
    y = rng.normal(scale=sqrt(s),size=(batch,m))+np.where(age,target[:,None],1.25)
    total = y.sum(axis=1)
    # Random priorities yield a uniform subset conditional on enough fresh dates.
    rank = rng.random((batch,m))
    choice = np.argpartition(np.where(age,rank,2.),k-1,axis=1)[:,:k]
    enough = age.sum(axis=1)>=k
    observed = np.take_along_axis(y,choice,axis=1).sum(axis=1)*enough
    idx = loss(total,observed,enough*k,target,m,s)
    confirmed = (rng.random((batch,m))<rate)&age
    cnt = confirmed.sum(axis=1)
    ind = loss(total,read(y,confirmed),cnt,target,m,s)
    return np.column_stack([idx,ind,idx-ind,~enough,cnt==0,cnt,(total/m-target)**2])


def run(item):
    i,(m,k,s) = item
    p = m**(-.75)
    row = curve(m,p,k,s)
    seed = START+i
    rng = np.random.default_rng(seed)
    batch = 128 if m==4096 else 512
    values = np.vstack([draw(rng,m,p,k,s,row["revealer"],batch) for _ in range(N//batch)])
    expected = [row["indexed"],row["independent"],row["indexed"]-row["independent"],
                float(row["index_blank"]),row["independent_blank"],row["independent_n"],
                row["unmarked_mean"]]
    out = []
    for label,column,pred in zip(("index","ind","index_minus_ind","index_blank","ind_blank",
                                  "ind_count","unmarked"),values.T,expected,strict=True):
        mean = column.mean()
        se = column.std(ddof=1)/sqrt(N)
        out.append(dict(m=m,k=k,s=s,n=N,seed=seed,quantity=label,pred=pred,mean=mean,
                        se=se,difference=mean-pred,z=(mean-pred)/se if se>0 else ""))
    return out


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    jobs = enumerate(product((256,4096),(1,4),(.125,1.)))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        table(OUT/"paths.csv",(row for block in pool.map(run,jobs) for row in block))
