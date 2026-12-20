"""Population-level ablations for G4a. No inference about exact identity counts."""
import csv
from collections import Counter,defaultdict
from math import sqrt

import numpy as np

from .common import table
from .assembly_score import clock
from .assembly_sample import load
from .assembly import as_dict
from .congestion import design,fields,HISTORY,METHODS,OUT,WEIGHT
from .crowd_panel import OUT as OLD


def rows(name):
    with (OUT/(name+".csv")).open(encoding="utf-8",newline="") as f:
        yield from csv.DictReader(f)


def metrics(c,a):
    x = as_dict(a)
    size = x["complete"][:,2]
    t = x["time"]
    arrived = t[:,2]>=0
    ongoing = (x["active"][:,-1]>0)&~arrived
    different = np.maximum(size**2-x["all_square"][:,2],0.)/np.maximum(1.,size)**2
    tilt = np.exp(-WEIGHT*x["complete"][:,3]/c.H)
    if not np.array_equal(size>0,arrived) or np.any((t[:,3]<0)&(x["active"][:,-1]>0)):
        raise ArithmeticError("missing record")
    return {"hit":arrived.astype(float),"distinct":different,"tilt":tilt},int(ongoing.sum())


def compare(c,a,forecasts,times,total):
    sample,timing,obs,ranks = [],[],[],[]
    data,censored = metrics(c,a)
    err = defaultdict(dict)
    for method in METHODS:
        key = c.name,method
        info = fields(c,method)
        p = forecasts[key]
        row,hist = clock(c,a,dict(p,establish=p["max_establish"]),times[key],total)
        timing.append(row|info)
        err[method]["clock"] = row["gap"]
        if not obs:
            obs = [dict(cell=c.name,time=r["time"],observed=r["observed"]) for r in hist]
        for metric,x in data.items():
            expected = float(p["establish" if metric=="hit" else metric])
            diff = x.mean()-expected
            se = x.std(ddof=1)/sqrt(len(x))
            err[method][metric] = abs(diff)
            missing = censored if metric!="tilt" else 0
            sample.append(dict(**info,metric=metric,observed=x.mean(),se=se,target=expected,
                               censored=missing,upper=min(1.,x.mean()+missing/c.n),difference=diff,
                               flag=int(abs(diff)>1.96*se)))
    for method,errors in err.items():
        for k,v in errors.items():
            col = [z[k] for z in err.values()]
            ranks.append(dict(**fields(c,method),metric=k,error=v,rank=1+sum(x<v for x in col),
                              first=int(v==min(col)),tied=int(col.count(v)>1)))
    return sample,timing,obs,ranks


def summary(ranks):
    groups = defaultdict(list)
    for r in ranks:
        for key in (r["power"],"all"):
            groups[r["scope"],key,r["metric"],r["method"]].append(r)
    for (scope,power,k,method),records in groups.items():
        e = [x["error"] for x in records]
        yield dict(scope=scope,power=power,metric=k,method=method,cells=len(e),
                   mean=np.mean(e),maximum=max(e),rank=np.mean([x["rank"] for x in records]),
                   best=sum(x["first"] for x in records))


def run():
    pred = {(r["cell"],r["method"]):r for r in rows("predictions")}
    times = defaultdict(list)
    for r in rows("calendar"):
        times[r["cell"],r["method"]].append(r)
    _,cells = design()
    count = Counter(c.case==HISTORY for c in cells)
    result = []
    for c in cells:
        old = c.case==HISTORY
        result.append(compare(c,load(c,OLD if old else OUT),pred,times,count[old]))
    for j,name in enumerate(("scores","timing","observed","ranks")):
        data = [row for batch in result for row in batch[j]]
        table(OUT/(name+".csv"),data)
        if name=="ranks":
            table(OUT/"summary.csv",summary(data))


if __name__=="__main__":
    run()
