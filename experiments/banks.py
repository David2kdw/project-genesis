"""Fixed-policy conditional lifetimes with several pre-filled registers."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from scipy.stats import binom
from scipy.linalg import eigvalsh_tridiagonal

from genesis.contexts import aggregate,independent_sign,moment_matrix
from genesis.lifetime import mean_time
from genesis.records import Register,Rule
from .common import table
from .scaling import exponent
from .renewal import Kernels

CONTEXTS=(1,2,4,8,16)


def onerun(job):
    (k,q,x),single=job
    r=Rule(switch=q)
    model=Register(r)
    pi=model.profile(x)
    v=pi.accuracy
    fresh=mean_time(independent_sign(single,v))[k//2-1]
    p=model.matrix(x).toarray()[::-1,::-1]
    y=(r.low+r.spread*model.match(x))[::-1]
    power=exponent(y,p)
    iid=exponent(y,np.tile([v,1-v],(2,1)))
    rows=[]
    for c in CONTEXTS:
        bank=aggregate(single,c)
        m=mean_time(bank,block=32,overwrite=True,band=2*k-1)
        value=binom.pmf(np.arange(c+1),c,1-v)@m[k//2-1::k]
        matrix=moment_matrix(p,y,power,c)
        # The raw tilted matrix can be very non-normal. The tridiagonal
        # matrix is diagonally similar to a symmetric one.
        naive=abs(max(abs(np.linalg.eigvals(matrix)))-1)
        sub=np.sqrt(matrix.diagonal(1)*matrix.diagonal(-1))
        radius=eigvalsh_tridiagonal(matrix.diagonal(),sub)[-1]
        err=abs(radius-1)
        ratio=(y[0]**power-p[0,0])/p[0,1]
        h=ratio**np.arange(c+1)
        residual=np.max(np.abs((matrix@h)/h-1))
        if max(err,residual)>1.e-10:
            raise ArithmeticError("spectral check failed")
        rows.append(dict(capacity=k,switch=q,x=x,contexts=c,mean=value,iid_mean=fresh,
                         power=power,iid_power=iid,spectral_error=err,relative_residual=residual,
                         raw_eigen_error=naive,mass_error=bank.error))
        del bank
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    jobs=list(product([16,32,64,128,256],[.01,.12],[.59,.75,.90]))
    rows=[]
    # Generate each small one-mark kernel in the parent so processes created
    # with either fork or spawn can work from normal NumPy arrays.
    builder=Kernels()
    tasks=[(j,builder.build(j[0],[(Rule(switch=j[1]),j[2])])[0]) for j in jobs]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for case in pool.map(onerun,tasks):
            rows.extend(case)
    table(Path("results/banks")/"lifetimes.csv",rows)


if __name__=="__main__":
    main()
