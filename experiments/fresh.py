"""C5c. Age effects without finite destinations. Exact integer bounds."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

from genesis.fresh import expected,grid
from .common import table

OUT = Path("results/fresh")
RESOLUTIONS = (32,128,512)
AGE = (100,150,200)


def calculate(job):
    length,per_kyr,r = job
    d = Fraction(length,per_kyr)
    rows = []
    laws = {mode:grid(d,r,AGE,mode) for mode in ("active","viable","mean")}
    if d<=4 and laws["active"]!=laws["viable"]:
        raise ArithmeticError("unexplained gap")
    for t in AGE:
        for name,law in laws.items():
            x = law[t]
            base = dict(distance=length,speed=per_kyr/1000,delay=float(d),resolution=r,age=t,
                        kind=name)
            for estimand in ("point","avg"):
                a,b,den = (x[estimand+"_"+k] for k in ("lo","hi","den"))
                value = ""
                if name=="mean":
                    exact = expected(d,t,estimand=="avg")
                    if not a<=exact*den<=b:
                        raise ArithmeticError("convolution outside the envelope")
                    value = float(exact)
                rows.append(dict(**base,estimand=estimand,lo_num=a,hi_num=b,den=den,
                                 low=a/den,high=b/den,width=(b-a)/den,exact_mean=value))
    return rows


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    tasks = [(length,speed,r) for r in RESOLUTIONS for length in (25,100,200,300)
             for speed in (5,20,80)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = []
        for k,data in enumerate(pool.map(calculate,tasks)):
            print(k+1,len(tasks),tasks[k],flush=True)
            rows.extend(data)
    table(OUT/"bounds.csv",rows)
