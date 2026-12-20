"""Audit the first D2i data by reusing its exact streams and separating error sources."""
from __future__ import annotations

import csv
from itertools import product
from math import sqrt

import numpy as np

from .common import table
from .rare import OUT,curve
from .rare_paths import N,START
from .rare_check import weights


def audit(rng,m,p,k,s,rate,batch):
    dated = rng.random((batch,m))<p
    d = rng.normal(scale=sqrt(2),size=batch)
    z = rng.normal(scale=sqrt(s),size=(batch,m))
    u = rng.random((batch,m))
    live = dated.sum(axis=1)
    # Distinct calculation. Work with complete Boolean inclusion masks.
    pos = np.argpartition(np.where(dated,u,2.),k-1,axis=1)[:,:k]
    joint = np.zeros_like(dated)
    np.put_along_axis(joint,pos,True,axis=1)
    joint[live<k] = False
    individual = (rng.random((batch,m))<rate)&dated
    records = []
    for entry in (joint,individual):
        if np.any(entry&~dated):
            raise AssertionError("noncurrent selection")
        count = entry.sum(axis=1)
        w,v = weights(m,count,s)
        coef = v*(m-live)
        noise = np.sum(np.where(entry,w[:,None],v[:,None])*z,axis=1)
        cond = s*(count*w*w+(m-count)*v*v)
        records.append(np.stack((cond+2*coef*coef,coef*coef*(d*d-2),
                                 noise*noise-cond,2*coef*d*noise)))
    return np.stack((*records,records[0]-records[1]))


def main():
    first = {(int(d["m"]),int(d["k"]),float(d["s"]),d["quantity"]): d
             for d in csv.DictReader((OUT/"paths.csv").read_text().splitlines())}
    for i,(m,k,s) in enumerate(product((256,4096),(1,4),(.125,1.))):
        p = m**(-.75)
        rate = curve(m,p,k,s)["revealer"]
        rng = np.random.default_rng(START+i)
        batch = 128 if m==4096 else 512
        records = np.concatenate([audit(rng,m,p,k,s,rate,batch) for _ in range(N//batch)],axis=2)
        for key,val in zip(("index","ind","index_minus_ind"),records,strict=True):
            ref = first[m,k,s,key]
            reconstruction = val.sum(axis=0)
            g = float(ref["mean"])
            if abs(g-reconstruction.mean())>1.e-10:
                raise ArithmeticError("different realization")
            val[0] -= float(ref["pred"])
            for name,row in zip(("dates","change","noise","interaction"),val,strict=True):
                se = row.std(ddof=1)/sqrt(N)
                yield dict(m=m,k=k,s=s,seed=START+i,n=N,quantity=key,source=name,
                           mean=row.mean(),se=se,z=row.mean()/se,
                           tail=max(abs(row))/N,
                           reconstructed_mean=reconstruction.mean(),
                           maximum_observed_loss_difference=max(abs(reconstruction)))


if __name__=="__main__":
    table(OUT/"audit.csv",main())
