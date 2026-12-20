"""D2f. Numerical comparison to exact mask sums and finite-sample benchmark."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from math import sqrt
import ctypes
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from genesis.epochs import finite,linear,moments,orient
from .epoch_paths import OUT,BATCH,SAMPLES,sample
from .common import table

FIRST = 59190000


def compile_grid():
    build = Path(".build")
    build.mkdir(exist_ok=True)
    target = build/"epoch_grid.so"
    src = Path(__file__).with_suffix(".cpp")
    with tempfile.TemporaryDirectory(dir=build) as folder:
        tmp = Path(folder)/target.name
        subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-shared","-fPIC",
                        "-O3","-Wall","-Wextra","-Wpedantic","-o",str(tmp),str(src)],check=True)
        tmp.replace(target)
    return str(target.resolve())


class Grid:
    def __init__(self,path):
        self.native = ctypes.CDLL(path).epoch_grid
        dptr = np.ctypeslib.ndpointer(dtype=np.float64,flags=["C_CONTIGUOUS","ALIGNED"])
        self.native.argtypes = [ctypes.c_int,ctypes.c_int,dptr,dptr]+[ctypes.c_double]*4+[dptr]
        self.native.restype = ctypes.c_int

    def __call__(self,y,h,s,precision=1.,phase=0.,margin=8.):
        y,h = (np.ascontiguousarray(v,dtype=float) for v in (y,h))
        if (y.ndim!=2 or h.shape!=y.shape or y.shape[0]>1_000_000 or y.shape[1]>64):
            raise ValueError("pass equally sized 2D arrays with at most 64 records per archive")
        out = np.empty((len(y),3))
        rc = self.native(len(y),y.shape[1],y,h,s,precision,phase,margin,out)
        if rc!=0:
            raise ArithmeticError(f"epoch grid failed, code {rc}")
        return out.T


def control(path):
    rng = np.random.default_rng(59188999)
    grid = Grid(path)
    for m,s in product(range(1,15),(.01,.125,1.,5.)):
        n = 16
        target,old,t,y,conf = sample(rng,n,m,s,.5*m)
        y += np.tile(np.array([-1234.,-.2,0.,120.]),4)[:,None]
        for name,h in zip(("unknown","noisy","erased","known"),
                          (np.zeros_like(t),*conf,t),strict=True):
            mean,v,nodes = grid(y,h,s)
            x,u = np.array([finite(a,b,s) for a,b in zip(y,h,strict=True)]).T
            mx,vx,_ = grid(y[:,::-1]+8.,h[:,::-1],s)
            dm = abs(mean-x).max()
            dv = abs(v-u).max()
            sm = abs(mx-8.-mean).max()
            sv = abs(vx-v).max()
            if max(dm,dv,sm,sv)>2.e-6:
                raise ArithmeticError((m,s,name,dm,dv,sm,sv))
            yield dict(m=m,noise=s,type=name,samples=n,nodes=int(nodes.max()),mean=dm,
                       variance=dv,shift_mean=sm,shift_variance=sv)


def run(job):
    i,b,s,path = job
    m = 32
    seed = FIRST+i
    grid = Grid(path)
    rng = np.random.default_rng(seed)
    outcomes = []
    checks = []
    for j in range(SAMPLES//BATCH):
        target,old,age,y,conf = sample(rng,BATCH,m,s,b)
        trial = []
        center,radius = (target+old)/2,abs(target-old)/2
        for h in conf:
            estimate,variances,nodes = grid(y,h,s)
            if j==0:
                x,v,_ = grid(y,h,s,precision=1.6,phase=.37,margin=10.)
                checks.append((max(abs(x-estimate)),max(abs(v-variances))))
            oracle = orient(y,h,s,center=center,radius=radius)
            fixed = linear(y,h,s)
            moment = moments(y,h,s)
            # Conditional variance if the unordered levels were known.
            oracle_variance = np.maximum(0.,radius**2-(oracle-center)**2)
            trial.append(np.stack((variances,(estimate-target)**2,(fixed-estimate)**2,
                                   (moment-estimate)**2,oracle_variance,
                                   (fixed-target)**2,(moment-target)**2,nodes),axis=0))
        outcomes.append(np.stack(trial))
    data = np.concatenate(outcomes,axis=-1)
    diff = data[1,0]-data[0,0]
    rows = []
    for k,name in enumerate(("noisy","erased")):
        v,x,f,r,q,u,w,nodes = data[k]
        row = dict(m=m,noise=s,total_bits=b,design=name,samples=SAMPLES,seed=seed)
        for label,val in (("minimax",v),("realized",x),("residual",x-v),("linear_excess",f),
                          ("moment_excess",r),("oracle",q),("order",diff),
                          ("linear_residual",u-v-f),("moment_residual",w-v-r)):
            row[label] = val.mean()
            row[label+"_se"] = val.std(ddof=1)/sqrt(SAMPLES)
        row.update(checked=BATCH,gap_mean=checks[k][0],gap_variance=checks[k][1],
                   max_nodes=int(nodes.max()))
        if max(checks[k])>2.e-6:
            raise ArithmeticError("resolution")
        rows.append(row)
    return rows


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--check-only",action="store_true")
    args = p.parse_args()
    path = compile_grid()
    checks = list(control(path))
    table(OUT/"mask_check.csv",checks)
    print("largest mean, variance errors",max(x["mean"] for x in checks),
          max(x["variance"] for x in checks),flush=True)
    if not args.check_only:
        jobs = [(i,b,s,path) for i,(b,s) in enumerate(product((1.,4.,16.),(.01,.125,1.)))]
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            rows = []
            for pair in pool.map(run,jobs):
                rows.extend(pair)
                print(pair[0]["seed"],pair[0]["order"],pair[0]["order_se"],flush=True)
        table(OUT/"finite.csv",rows)
