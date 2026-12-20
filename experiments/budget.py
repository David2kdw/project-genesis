"""C4c. Finite attempts sampled on local catalogue geometry and synthetic controls."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from genesis.grouping import Partition
from . import sky,cns5
from .common import stats,table
from .reach import Graph,Reach,compile_library

OUT = Path("results/budget")
SCENES = ("all","primary","angular","rigid")
RADII = (1.5,1.8,2.,2.15,2.3,2.5,2.75,3.,3.5,4.)
BUDGETS = (1.,3.,6.,12.)
REPLICATES = 128
DRAWS = 8


def setup(path,shared):
    global _lib,_fixed,_part
    _lib = Reach(shared)
    s = sky.samples(cns5.verify(path.read_bytes()))
    _fixed = {k: Graph.from_positions(s[k],RADII) for k in SCENES[:2]}
    _part = Partition.build(s["all"],.1)


def worker(job):
    name,j = job
    seed = 14300000+10000*SCENES.index(name)+2*j
    if name in _fixed:
        graph = _fixed[name]
    elif name=="angular":
        p = _part.points
        v = np.random.default_rng(seed).normal(size=p.shape)
        pos = v*(np.linalg.norm(p,axis=1)/np.linalg.norm(v,axis=1))[:,None]
        graph = Graph.from_positions(pos,RADII)
    elif name=="rigid":
        pos,_,_ = _part.rotate(np.random.default_rng(seed))
        graph = Graph.from_positions(pos,RADII)
    else:
        raise ValueError(name)
    n = len(graph.first)-1
    upper = _lib.solve(graph,np.zeros(len(graph.dest)),[np.inf])[:,0]
    result = np.empty((DRAWS,len(RADII),len(BUDGETS)+1),np.int32)
    result[:,:,-1] = upper
    rng = np.random.default_rng(seed+1)
    for i in range(DRAWS):
        result[i,:,:-1] = _lib.solve(graph,rng.exponential(size=len(graph.dest)),BUDGETS)
    if np.min(np.diff(result,axis=2))<0 or np.min(np.diff(upper))<0:
        raise ArithmeticError("reach cannot fall under added edge intensities")
    return n,seed,result


def summaries(path,out):
    with np.load(path) as a:
        assert tuple(a["scenes"])==SCENES and tuple(a["radii"])==RADII
        assert tuple(a["budgets"])==(*BUDGETS,np.inf)
        pairs,sizes = a["pairs"],a["sizes"]
    data = pairs/sizes[:,None,None,None,None]**2
    rows = []
    for j,name in enumerate(SCENES):
        x = data[j]
        if name in SCENES[:2]:
            x = x.reshape(-1,*x.shape[2:])
        else:
            x = x.mean(axis=1)
        for i,r in enumerate(RADII):
            for l,m in enumerate((*BUDGETS,"all")):
                y = x[:,i,l]
                delta = y-x[:,i-1,l] if i else None
                step = stats(delta) if i else None
                rows.append(dict(scene=name,n=sizes[j],independent=len(y),radius=r,mean_attempts=m,
                                 **stats(y),ratio_of_means=y.mean()/x[:,i,-1].mean(),
                                 change=step["mean"] if i else "",
                                 change_mcse=step["mcse"] if i else "",
                                 change_z=step["mean"]/step["mcse"] if i and step["mcse"] else ""))
    table(out,rows)
    negative = [r for r in rows if r["change"]!="" and r["change"]<0]
    print("Negative changes",len(negative),"out of",len(SCENES)*(len(RADII)-1)*len(BUDGETS))
    for r in negative:
        print(r["scene"],r["mean_attempts"],r["radius"],r["change"],r["change_z"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--path",type=Path,default=cns5.DEFAULT)
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--summary-only",action="store_true")
    args = parser.parse_args()
    path = OUT/"pairs.npz"
    if args.summary_only:
        summaries(path,OUT/"summary.csv")
        return
    lib = compile_library()
    jobs = [(k,j) for k in SCENES for j in range(REPLICATES)]
    result,seeds,sizes = [],[],[]
    with ProcessPoolExecutor(max_workers=args.workers,initializer=setup,initargs=(args.path,lib)) as pool:
        for j,(n,seed,counts) in enumerate(pool.map(worker,jobs)):
            result.append(counts)
            seeds.append(seed)
            sizes.append(n)
            if j%32==0:
                print(j,jobs[j],flush=True)
    sizes = np.array(sizes).reshape(len(SCENES),REPLICATES)
    assert np.all(sizes==sizes[:,:1])
    OUT.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(path,pairs=np.stack(result).reshape(len(SCENES),REPLICATES,DRAWS,
                                                            len(RADII),len(BUDGETS)+1),
                        seeds=np.array(seeds).reshape(len(SCENES),REPLICATES),
                        sizes=sizes[:,0],scenes=SCENES,radii=RADII,budgets=(*BUDGETS,np.inf))
    summaries(path,OUT/"summary.csv")


if __name__=="__main__":
    main()
