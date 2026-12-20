"""H4g. Score finite trajectories against predictions fixed at 2239e9a."""
from __future__ import annotations

import csv
from collections import defaultdict

import numpy as np

from .common import table
from .establish import wilson
from .parts_plan import OUT,design,METHODS
from .parts_kernel import DATES,METRICS,FIRST,validate
from .parts_sample import FIELDS
from .saddle_score import moments,se


def read(name):
    with (OUT/(name+".csv")).open() as f:
        return list(csv.DictReader(f))


def load(c,p):
    if tuple(p[c.name()+"_dates"])!=c.dates:
        raise ValueError("census dates changed")
    data = tuple(p[c.name()+"_"+k] for k in FIELDS)
    validate(c,c.n,*data)
    return data


def details(c):
    return dict(id=c.name(),family=c.family,variant=c.variant,m=c.m,K=c.K,h=c.h,
                main=int(c.variant in ("equal","four") and c.m>=160),n=c.n)


def passage(c,hits):
    for j,key in enumerate(DATES):
        u = hits[:,j]
        yield dict(**details(c),outcome=key,**moments(u/c.units,(.1,.5)),
                   mean_steps=u.mean(),steps_se=se(u),max_steps=u.max())


def census(cfg,c,hits,snap):
    for j,(time,date) in enumerate(zip(cfg["times"],c.dates)):
        a,b,labels,aa,ab,bb,peak = snap[:,j].T
        ok = hits[:,0]>date
        live = hits[:,1]>date
        l,r = wilson(ok.sum(),c.n)
        x = dict(**details(c),units=time,date=date,scaled=date/c.units,eligible=ok.sum(),
                 survival=ok.mean(),mcse=se(ok),lo=l,hi=r,alive=live.sum(),
                 above=(a>c.cut).sum(),density=a.mean()/c.K,labels=labels.mean())
        n = a[ok].astype(float)
        m = b[ok].astype(float)
        # Raw integer products in the archive. Subtract the uniform share
        # term before scaling, using float64 to avoid h*K^2 integer overflow.
        for name,series in (("departure",(aa[ok]/(n*n)-1./c.h)*c.m**2),
                            ("cross",(ab[ok]/(n*m)-1./c.h)*c.m**2),
                            ("previous",(bb[ok]/(m*m)-1./c.h)*c.m**2),
                            ("peak",peak[ok]/n),("retained",labels[ok]/c.h)):
            x[name] = series.mean() if len(series) else None
            x[name+"_se"] = se(series) if len(series)>1 else None
        yield x


def difference(c,method,outcome,q,target,observed,error,days=None,eligible=None):
    gap = observed-target if observed is not None else None
    return dict(**details(c),method=method,outcome=outcome,units=days,eligible=eligible,quantity=q,
                predicted=target,observed=observed,mcse=error,gap=gap,
                absolute=abs(gap) if gap is not None else None,
                z=gap/error if gap is not None and error else None)


def compare(c,clocks,counts,forecast,checks):
    for method in METHODS:
        if (c.name(),method) not in forecast:
            if method=="lag" and c.growing:
                continue
            raise ValueError("missing alternative")
        target = forecast[c.name(),method]
        for x in clocks:
            for q,predict,uncertainty in (("mean","mean","mcse"),("var","variance","var_se"),
                                          ("lap1","lap1","lap1_se"),("lap2","lap2","lap2_se")):
                yield difference(c,method,x["outcome"],q,float(target[predict]),x[q],x[uncertainty])
        for x in counts:
            d = checks[c.name(),method,x["units"]]
            if int(d["date"])!=x["date"]:
                raise ValueError("date in forecast")
            for q,predict,error in (("survival","survival","mcse"),
                                    ("departure","departure","departure_se"),
                                    ("cross","departure","cross_se")):
                if method=="lag" and q=="departure":
                    # Exact lag-one proxy concerns the cross product, not the square.
                    continue
                yield difference(c,method,"low",q,float(d[predict]),x[q],x[error],x["units"],
                                 c.n if q=="survival" else x["eligible"])


def grouped(scores):
    tables = defaultdict(list)
    for r in scores:
        if r["quantity"] in ("survival","cross","departure") and r["units"] not in (.25,1,2):
            continue
        for group in ("growing" if r["variant"] in ("equal","four","fifth") else "fixed",
                      "main" if r["main"] else None):
            if group is not None:
                tables[group,r["method"],r["outcome"],r["units"],r["quantity"]].append(r)
    for (g,k,out,t,q),v in tables.items():
        good = [x for x in v if x["gap"] is not None]
        e = [x["mcse"] for x in good if x["mcse"] is not None]
        y = np.array([x["gap"] for x in good])
        yield dict(group=g,method=k,outcome=out,units=t,quantity=q,cells=len(v),measured=len(good),
                   primary=int(g=="main" and out=="low" and (q=="mean" or
                               (q=="survival" and t in (1,2)))),
                   bias=y.mean() if len(y) else None,mae=abs(y).mean() if len(y) else None,
                   maximum=abs(y).max() if len(y) else None,
                   rms_se=np.linalg.norm(e)/np.sqrt(len(e)) if e else None)


def main():
    cfg,cells,_ = design()
    inputs = {x["id"]:x for x in read("inputs")}
    forecasts = {(x["id"],x["method"]):x for x in read("forecast")}
    checks = {(x["id"],x["method"],float(x["units"])):x for x in read("checkpoints")}
    scores,times,counts = [],[],[]
    with np.load(OUT/"paths.npz",allow_pickle=False) as p:
        if tuple(p["events"])!=DATES or tuple(p["metrics"])!=METRICS or tuple(p["first_fields"])!=FIRST:
            raise ValueError("archive format")
        for c in cells:
            d = inputs[c.name()]
            if (any(int(d[k])!=getattr(c,k) for k in ("K","n","h","init","cut"))
                    or abs(c.rule.same-float(d["same"]))>1.e-10):
                raise ValueError("input parameters")
            h,y,_ = load(c,p)
            t = list(passage(c,h))
            a = list(census(cfg,c,h,y))
            times.extend(t)
            counts.extend(a)
            scores.extend(compare(c,t,a,forecasts,checks))
    table(OUT/"times.csv",times)
    table(OUT/"census.csv",counts)
    table(OUT/"scores.csv",scores)
    table(OUT/"summary.csv",grouped(scores))


if __name__=="__main__":
    main()
