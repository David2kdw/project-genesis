"""D1c. Gap-wise route comparisons with and without intact-history relabeling."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import mannwhitneyu,rankdata

from .common import table
from .flight_shape import counts
from .flights import OUT,eligible
from .paths import Track,separation
from .pigeons import PATH,filenames,manifest,verify

RULES = ("mean250","all","max250")


def read_scores():
    with (OUT/"measures.csv").open(encoding="utf8") as f:
        return {(int(r["block"]),int(r["unit"])):r for r in csv.DictReader(f)
                if r["arm"]=="chain" and r["spec"]=="main" and int(r["trial"])==12}


def endpoints(path):
    """Choose exactly the D1a retained endpoints. Check masks against raw data."""
    rows = read_scores()
    verify(path)
    with ZipFile(path) as z:
        plan = manifest(z)
        files = filenames(z,plan)
        data = {}
        for r in plan:
            if r.arm!="chain" or r.trial!=12:
                continue
            b,i = r.block,r.unit
            rec = rows[b,i]
            if not eligible(rec,"all"):
                continue
            full = [Track.parse(z.read(files[k])).trim() for k in r.keys()]
            np.testing.assert_allclose(separation(full),
                                       [float(rec["mean_m"]),float(rec["max_m"])],atol=1.e-6)
            data[b,i] = tuple(x.pos for x in full)
    return data


def rawdist(job):
    b,c,x,y = job
    trees = {k:[cKDTree(p) for p in v] for k,v in (x|y).items()}
    items = []
    for (_,i),left in x.items():
        for (_,j),right in y.items():
            for l,u in enumerate(left):
                for r,v in enumerate(right):
                    select = int(l==0 and r==len(right)-1)
                    if c-b==1 and not select:
                        continue
                    forward = trees[c,j][r].query(u)[0].mean()
                    back = trees[b,i][l].query(v)[0].mean()
                    items.append(dict(first=b,second=c,gap=c-b,early=i,late=j,
                                      role1=l,role2=r,selected=select,
                                      forward=forward,symmetric=(forward+back)/2))
    return items


def distances(path,workers):
    data = endpoints(path)
    jobs = [(b,c,{k:v for k,v in data.items() if k[0]==b},
             {k:v for k,v in data.items() if k[0]==c}) for b,c in combinations(range(1,6),2)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        measures = [r for part in pool.map(rawdist,jobs) for r in part]
    table(OUT/"pooled_distances.csv",measures)


def rank_sd(ranks,n):
    """Random subset of n ranks without replacement. Includes any ties."""
    m = len(ranks)
    return np.sqrt(n*(m-n)*np.var(ranks)/(m-1))


def assignment_sd(arr):
    """SD of a uniformly random diagonal sum, arbitrary square array."""
    centered = arr-arr.mean(axis=0)-arr.mean(axis=1,keepdims=True)+arr.mean()
    return np.sqrt(np.sum(centered**2)/(len(arr)-1))


def bundled(data,units,weights):
    """Fixed early rows, permute bundles of later blocks indexed by columns."""
    ix = {i:j for j,i in enumerate(units)}
    arr = np.zeros((len(ix),len(ix)))
    n = np.zeros_like(arr,dtype=int)
    for r,w in zip(data,weights,strict=True):
        i,j = ix[r["early"]],ix[r["late"]]
        arr[i,j] += w
        n[i,j] += 1
    if (n!=n[0]).any():
        raise ValueError("must keep complete early units")
    below,hi,k = counts(arr)
    return dict(below=below,ties=hi-below,total=k,p=hi/k,sd=assignment_sd(arr))


def analyze(data,units,measure,copies):
    w = np.repeat([float(r[measure]) for r in data],copies)
    idx = np.repeat([r["early"]==r["late"] for r in data],copies)
    a,b = w[idx],w[~idx]
    mwu = mannwhitneyu(a,b,alternative="two-sided",method="asymptotic")
    rank = rankdata(w)
    if units is None:
        exact = {k:"" for k in ("below","ties","total","p","sd")}
        bymean = exact.copy()
    else:
        exact = bundled(data,units,rank.reshape(-1,copies).sum(axis=1))
        bymean = bundled(data,units,w.reshape(-1,copies).sum(axis=1))
    return dict(early_n="" if units is None else len(units),within_n=len(a),across_n=len(b),
                within_mean=a.mean(),across_mean=b.mean(),within_median=np.median(a),
                across_median=np.median(b),prob_closer=1-mwu.statistic/(len(a)*len(b)),
                naive_U=mwu.statistic,naive_p=mwu.pvalue,naive_sd=rank_sd(rank,len(a)),
                **{"rank_"+k:v for k,v in exact.items()},mean_p=bymean["p"],
                rank_two=("" if units is None else min(1.,2*exact["p"],
                                                 2*(1-exact["below"]/exact["total"]))))


def summarize():
    with (OUT/"pooled_distances.csv").open(encoding="utf8") as f:
        raw = [{k:(float(v) if k in ("forward","symmetric") else int(v))
                for k,v in r.items()} for r in csv.DictReader(f)]
    scores = read_scores()
    out = []
    for rule in RULES:
        keep = {k for k,r in scores.items() if eligible(r,rule)}
        for gap in range(1,5):
            units = None
            if gap>=3:
                units = [i for i in range(1,11) if all((b,i) in keep for b in range(1,6-gap))]
            for roles in (("one",) if gap==1 else ("all","one")):
                data = [r for r in raw if r["gap"]==gap and (roles=="all" or r["selected"])
                        and (r["first"],r["early"]) in keep and (r["second"],r["late"]) in keep
                        and (units is None or (r["early"] in units and r["late"] in units))]
                for measure in ("symmetric","forward"):
                    base = analyze(data,units,measure,1)
                    more = analyze(data,units,measure,4)
                    if (base["rank_p"]!=more["rank_p"] or base["mean_p"]!=more["mean_p"]):
                        raise ArithmeticError("duplication should have no effect on bundling")
                    for k,result in ((1,base),(4,more)):
                        out.append(dict(rule=rule,roles=roles,gap=gap,metric=measure,copies=k,
                                        **result))
    table(OUT/"pooled.csv",out)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--summarize",action="store_true")
    p.add_argument("--path",type=Path,default=PATH)
    p.add_argument("--workers",type=int,default=1)
    args = p.parse_args()
    if not args.summarize:
        distances(args.path,args.workers)
    summarize()
