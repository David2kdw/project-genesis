"""C4d. Aggregate isolated changes in measured point sets, no coordinates exported."""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from genesis.smallreach import canonical,contrast,interval
from . import cns5,sky
from .common import table
from .motifs import BUDGETS,OUT,PATH,PAW,code


def sweep(x,limit=4.,*,only_path=False):
    """Visit every edge in sorted length order, collapsing large sets permanently."""
    pairs = cKDTree(x).query_pairs(limit,output_type="ndarray")
    d = np.linalg.norm(x[pairs[:,0]]-x[pairs[:,1]],axis=1)
    order = np.argsort(d,kind="stable")
    tie = np.diff(d[order])==0.
    tied = (np.r_[False,tie]|np.r_[tie,False]) if len(d) else np.empty(0,bool)
    n = len(x)
    part = list(range(n))
    nodes = [[i] for i in range(n)]
    links = [set() for _ in range(n)]
    excluded = Counter()
    steps = Counter()
    cap = 4 if only_path else 7
    hits = 0
    for (u,v),ignore in zip(pairs[order].tolist(),tied.tolist()):
        a,b = part[u],part[v]
        # A label of -1 denotes a vertex already in a larger component.
        if a==b==-1:
            excluded["ties" if ignore else "large"] += 1
            continue
        merged = a!=b
        if merged:
            group = ([] if a<0 else nodes[a])+([] if b<0 else nodes[b])
            if a<0 or b<0 or len(group)>cap:
                for i in group:
                    part[i] = -1
                excluded["ties" if ignore else "large"] += 1
                continue
            for i in nodes[b]:
                part[i] = a
            nodes[a] = group
        else:
            group = nodes[a]
        if ignore:
            excluded["ties"] += 1
        elif only_path:
            if (len(group)==4 and not merged and len(links[u])+len(links[v])==3
                    and sorted(len(links[i]) for i in group)==[1,1,2,2]):
                hits += 1
        else:
            ids = {node:j for j,node in enumerate(group)}
            adj = [sum(1<<ids[j] for j in links[node]) for node in group]
            before = canonical(tuple(adj))
            adj[ids[u]] |= 1<<ids[v]
            adj[ids[v]] |= 1<<ids[u]
            after = canonical(tuple(adj))
            steps[before,after,merged] += 1
            hits += int(before==PATH and after==PAW)
        links[u].add(v)
        links[v].add(u)
    if not only_path:
        assert sum(steps.values())+sum(excluded.values())==len(d)
    return steps,excluded,hits


@lru_cache(maxsize=4096)
def effects(a,b):
    unit,poly = contrast(a,b)
    results = []
    for m in BUDGETS:
        lo,hi = interval(unit,poly,m)
        sign = "gain" if lo>0 else "loss" if hi<0 else "zero" if lo==hi==0 else "open"
        results.append((m,sign,float((lo+hi)/2),float(hi-lo)))
    return results


def analyze_sets(samples):
    rows,summary = [],[]
    for name in ("all","primary"):
        x = samples[name]
        steps,excluded,hits = sweep(x)
        assert hits==sweep(x,only_path=True)[2]
        n = len(x)
        print(name,n,len(steps),sum(steps.values()),dict(excluded),hits,flush=True)
        for (a,b,merged),freq in sorted(steps.items()):
            for m,sign,change,width in effects(a,b):
                rows.append(dict(scene=name,n=n,component=len(a),before=code(a),after=code(b),
                                 merge=int(merged),frequency=freq,budget=m,sign=sign,
                                 pair_change=change,enclosure_width=width,
                                 fraction_change=change/(n*n)))
        for m in BUDGETS:
            sel = [d for d in rows if d["scene"]==name and d["budget"]==m]
            counts = Counter()
            for d in sel:
                counts[d["sign"]] += d["frequency"]
            negative = [d for d in sel if d["sign"]=="loss"]
            summary.append(dict(scene=name,budget=m,n=n,total=sum(counts.values())+sum(excluded.values()),
                                excluded_large=excluded["large"],excluded_ties=excluded["ties"],
                                tested=sum(counts.values()),gain=counts["gain"],zero=counts["zero"],
                                loss=counts["loss"],inconclusive=counts["open"],
                                merger_losses=sum(d["frequency"]*d["merge"] for d in negative),
                                path_to_paw=hits,
                                largest_decline=max((-d["fraction_change"] for d in negative),default=0.),
                                total_declines=-sum(d["fraction_change"]*d["frequency"] for d in negative)))
            print(summary[-1],flush=True)
    table(OUT/"transitions.csv",rows)
    table(OUT/"summary.csv",summary)


def prepare(path):
    global _catalogue,_p
    _catalogue = cns5.verify(path.read_bytes())
    _p = sky.samples(_catalogue)["all"]


def trial(job):
    name,seed = job
    rng = np.random.default_rng(seed)
    if name=="parallax":
        plx = _catalogue[:,6]+rng.normal(size=len(_catalogue))*_catalogue[:,7]
        use = plx>=40.
        x = cns5.coordinates(_catalogue[use],plx=plx[use])
    elif name=="angular":
        v = rng.normal(size=_p.shape)
        x = v*(np.linalg.norm(_p,axis=1)/np.linalg.norm(v,axis=1))[:,None]
    else:
        raise ValueError(name)
    return dict(setup=name,seed=seed,n=len(x),motifs=sweep(x,only_path=True)[2])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--path",type=Path,default=cns5.DEFAULT)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    analyze_sets(sky.samples(cns5.verify(args.path.read_bytes())))
    jobs = [(name,14400000+1000*j+i) for j,name in enumerate(("angular","parallax"))
            for i in range(255)]
    with ProcessPoolExecutor(max_workers=args.workers,initializer=prepare,initargs=(args.path,)) as pool:
        rows = list(pool.map(trial,jobs))
    table(OUT/"frequency.csv",rows)
    for name in ("angular","parallax"):
        x = np.array([r["motifs"] for r in rows if r["setup"]==name])
        print(name,x.mean(),np.quantile(x,[.025,.5,.975]),flush=True)


if __name__=="__main__":
    main()
