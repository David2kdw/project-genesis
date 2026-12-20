"""Read frozen forecasts without resimulation, audit launches and score F5d."""
from __future__ import annotations

from collections import defaultdict
import csv
from math import hypot, sqrt

import numpy as np

from .common import table
from .crossover import OUT, design, profile


def records(name):
    with (OUT/(name+".csv")).open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f))


def load(cfg,cell):
    with np.load(OUT/(cell.name()+".npz"),allow_pickle=False) as data:
        t,x = data["duration"],data["census"].astype(np.int64)
        if not np.array_equal(data["checks"],[0,*cfg["profiles"]]):
            raise ArithmeticError("time schedule mismatch")
    m = x.sum(axis=(2,3,4))
    if len(t)!=cell.n or np.any(x<0) or np.any(m>cell.H**2) or np.any(t<=0):
        raise ArithmeticError("invalid count archive")
    if not np.array_equal(m>0,t[:,None]>cell.H*np.array([0,*cfg["profiles"]])):
        raise ArithmeticError("invalid absorption")
    if cell.opening=="mixture":
        if np.any(x[:,0]!=cell.initial()):
            raise ArithmeticError("invalid finite preparation")
    elif (np.any(x[:,0,:,:,:2]) or np.any(m[:,0]!=cell.H**2) or
          (cell.opening=="aligned" and np.any(x[:,0,0,0,2]!=cell.H**2))):
        raise ArithmeticError("invalid dense preparation")
    diff = 2*x[:,1:,0].sum(axis=(2,3))-m[:,1:]
    return t/cell.H,list(profile(cfg["profiles"],m[:,1:]/cell.H,diff/cell.H))


def residual(case,method,metric,time,mean,se,predicted,se_pred):
    denom = hypot(se,se_pred)
    err = predicted-mean
    return dict(**case.descriptors(),method=method,metric=metric,time=time,
                observed=mean,se=se,predicted=predicted,se_pred=se_pred,error=err,
                combined=denom,z=err/denom if denom else "",miss=int(abs(err)>1.96*denom))


def score(cfg,cases):
    plan = records("forecast")
    estimates = {q["key"]:q for q in records("sde")}
    paths = {(r["key"],int(r["time"])):r for r in records("profiles")}
    outcomes,series,checks = [],[],[]
    for case,row in zip(cases,plan,strict=True):
        if (row["cell"]!=case.name() or int(row["n"])!=case.n or row["joint"]!=case.name(True)
            or row["adjusted"]!=case.name() or abs(float(row["mu"])-case.error)>1.e-11):
            raise ArithmeticError("forecast case mismatch")
        t,trace = load(cfg,case)
        mean = t.mean()
        se = t.std(ddof=1)/sqrt(case.n)
        lo,med,hi = np.quantile(t,[.1,.5,.9])
        outcomes.append(dict(**case.descriptors(),mean=mean,se=se,sd=t.std(ddof=1),
                             q10=lo,median=med,q90=hi,minimum=t.min(),maximum=t.max()))
        series.extend(dict(cell=case.name(),**r) for r in trace)
        checks.append(residual(case,"scalar","lifetime","",mean,se,float(row["scalar"]),0.))
        for method in ("joint","adjusted"):
            key = row[method]
            s = estimates[key]
            checks.append(residual(case,method,"lifetime","",mean,se,float(s["mean"]),float(s["se"])))
            for r in trace:
                p = paths[key,r["time"]]
                for metric in ("live","activity","bias","absolute"):
                    checks.append(residual(case,method,metric,r["time"],r[metric],r["se_"+metric],
                                           float(p[metric]),float(p["se_"+metric])))
    return outcomes,series,checks


def summary(checks):
    groups = defaultdict(list)
    for r in checks:
        for split in ("all","opening","h","power"):
            label = r[split] if split!="all" else ""
            groups[r["method"],r["metric"],r["time"],split,label].append(r)
    for (model,metric,time,split,label),rows in groups.items():
        errors = np.array([r["error"] for r in rows])
        actual = np.array([r["observed"] for r in rows])
        maximum = np.argmax(abs(errors))
        yield dict(method=model,metric=metric,time=time,group=split,label=label,cells=len(rows),
                   signed=errors.mean(),mae=abs(errors).mean(),largest=abs(errors[maximum]),
                   worst=rows[maximum]["cell"],rmse=np.sqrt(np.mean(errors**2)),
                   misses=sum(r["miss"] for r in rows),
                   mare=np.mean(abs(errors/actual)) if metric=="lifetime" else "")


def run():
    cfg,cases = design()
    outcomes,series,checks = score(cfg,cases)
    table(OUT/"durations.csv",outcomes)
    table(OUT/"histories.csv",series)
    table(OUT/"scores.csv",checks)
    table(OUT/"summary.csv",summary(checks))


if __name__=="__main__":
    run()
