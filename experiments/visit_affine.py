"""Generate integer witness proposals for the I4m independent verifier."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import math

import numpy as np

from .affine_opt import domain,propose,GRID
from .visit_equal import OUT,FIELDS,FLOORS,VISITS
from .common import table

MASS = 10**18
SCORE = 10**12


def balanced(v):
    v = np.maximum(0.,v)
    raw = [int(t*MASS/v.sum()) for t in v]
    raw[np.argmax(v)] += MASS-sum(raw)
    if min(raw)<0:
        raise ArithmeticError("normalization")
    return raw


def job(args):
    m,n,e = args
    f = float(e)
    g = domain(f,m,n,width=48,density=72)
    upper,i = propose(g)
    intercept = round(upper.a*SCORE)
    score = [round(x*SCORE) for x in upper.g]
    # Seek the lower pair independently on a low-visibility subinterval.
    # The certificate uses complete binomial counts and does not assume
    # that high counts are reported as a single symbol.
    h = domain(f,m,n,width=128,density=40,edge=48)
    lower,j = propose(h)
    slope = lower.residual/math.sqrt(lower.risk.max())
    p = balanced(lower.weights*(1+slope))
    q = balanced(lower.weights*(1-slope))
    pair = [[int(x),a,b] for x,a,b in zip(h.nodes,p,q,strict=True) if a+b>0]
    check = dict(visits=m,fields=n,floor=str(e),score=score,intercept=intercept,pair=pair)
    summary = dict(visits=m,fields=n,floor=str(e),upper_dimension=len(score),
                   upper_steps=i,upper_grid=len(g.nodes),upper_grid_risk=upper.risk.max(),
                   upper_grid_ratio=upper.risk.max()/upper.value,
                   lower_dimension=len(lower.g),lower_steps=j,lower_grid=len(h.nodes),
                   lower_grid_risk=lower.value,lower_grid_ratio=lower.risk.max()/lower.value)
    return check,summary


def main(workers):
    rows,proposals = [],[]
    tasks = [(m,n,e) for e in FLOORS for m in VISITS for n in FIELDS]
    with ProcessPoolExecutor(workers) as pool:
        for i,(check,row) in enumerate(pool.map(job,tasks),1):
            proposals.append(check)
            rows.append(row)
            if i%4==0:
                print(i,len(tasks),row["visits"],row["floor"],row["upper_grid_ratio"],flush=True)
    table(OUT/"search.csv",rows)
    data = dict(scale=GRID,mass=MASS,score=SCORE,cells=proposals)
    (OUT/"witnesses.json").write_text(json.dumps(data,separators=(",",":"))+"\n",encoding="utf8")


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=1)
    main(parser.parse_args().workers)
