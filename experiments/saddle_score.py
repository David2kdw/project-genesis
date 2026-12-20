"""Score complete clock trajectories against frozen predictions of H4."""
from __future__ import annotations

from collections import defaultdict
import csv

import numpy as np

from genesis.saddle import coefficients
from .common import table
from .saddle import EVENTS,FIRST
from .saddle_plan import design,OUT


def load(path,c):
    n = c.name()+"_"
    x = path[n+"events"].astype(np.int64)
    z = path[n+"control"]
    f = path[n+"first"].astype(np.int64)
    if x.shape!=(c.n,len(EVENTS)) or z.shape!=(c.n,) or f.shape!=(c.n,len(FIRST)):
        raise ArithmeticError("unexpected trial count")
    low,end,level,last = x.T
    hit,tickets,first,retry,extra = f.T
    if (np.any(low<1) or np.any(end<low) or np.any(x<0) or np.any(f<0) or np.any(last<=c.cut)
        or np.any(last>c.K) or np.any(level>c.cut) or np.any((level==0)!=(low==end))
        or np.any(hit>c.init) or np.any(tickets>2*c.init) or np.any(retry+first>tickets)
        or np.any(extra>retry) or np.any(first+extra>c.K) or not np.isfinite(z).all()
        or np.any((first+extra<=c.cut)!=(low==1))):
        raise ArithmeticError("capacity, first step or record failure")
    return low.astype(float),end.astype(float),z


def se(x):
    return x.std(ddof=1)/np.sqrt(len(x))


def key(c):
    return dict(case=c.case,K=c.K,lam=c.lam,start=c.start,n=c.n)


def moments(x,s):
    q1,q2 = (np.exp(-t*x) for t in s)
    v = x.var(ddof=1)
    return dict(mean=x.mean(),mcse=se(x),var=v,var_se=se((x-x.mean())**2),
                lap1=q1.mean(),lap1_se=se(q1),lap2=q2.mean(),lap2_se=se(q2),
                q05=np.quantile(x,.05),q50=np.quantile(x,.5),q95=np.quantile(x,.95))


def score(cfg,c,prediction,record):
    low,end,ctrl = record
    p = prediction["projection"]
    units = p["units"]
    if (p["init"]!=c.init or p["cut"]!=c.cut or p["n"]!=c.n
        or abs(p["B"]-c.B)>1.e-10 or abs(p["same"]-c.rule.same)>1.e-10):
        raise ArithmeticError("design mismatch")
    clocks,errors = [],[]
    for outcome,x in (("low",low),("extinct",end)):
        info = moments(x/units,cfg["laplace"])
        clocks.append(dict(**key(c),outcome=outcome,units=units,**info,steps=x.mean(),
                           steps_se=se(x),min_step=x.min(),max_step=x.max()))
        for method in ("projection","instant","independent"):
            q = prediction[method]
            row = dict(**key(c),outcome=outcome,method=method)
            for label,v,stderr in (
                ("mean",q["mean"]/units,"mcse"),("var",q["variance"]/units**2,"var_se"),
                ("lap1",q["lap1"],"lap1_se"),("lap2",q["lap2"],"lap2_se")):
                gap = info[label]-v
                row.update({label:v,label+"_gap":gap,label+"_se":info[stderr],
                            label+"_z":gap/info[stderr],label+"_rel":gap/v})
            errors.append(row)
    adjusted = low-ctrl
    interval = end-low
    loc = dict(**key(c),units=units,leading=p["mean"],expected_start=p["start_log"],
               expected_end=p["end_log"],raw=low.mean(),raw_se=se(low),
               control=ctrl.mean(),control_se=se(ctrl),control_z=ctrl.mean()/se(ctrl),
               adjusted=adjusted.mean(),adjusted_se=se(adjusted),
               variance_ratio=low.var()/adjusted.var(),start_delay=adjusted.mean()-p["mean"],
               start_gap=adjusted.mean()-p["low"],tail=interval.mean(),tail_se=se(interval),
               tail_gap=interval.mean()-p["end_log"],
               tail_abs=np.abs(interval-p["end_log"]).mean(),
               adjusted_total=(end-ctrl).mean(),adjusted_total_se=se(end-ctrl),
               total_gap=(end-ctrl).mean()-p["extinct"])
    return clocks,errors,loc


def slopes(series,scales):
    for (case,lam,start),y in series.items():
        y = sorted(y,key=lambda r:r["K"])
        z = scales[case]
        for qty,v,sekey,target in (
            ("low_raw",lambda r:r["raw"]-r["leading"],"raw_se",z.start_log if start=="center" else 0.),
            ("low",lambda r:r["start_delay"],"adjusted_se",z.start_log if start=="center" else 0.),
            ("tail",lambda r:r["tail"],"tail_se",z.end_log)):
            for n in (4,2,7):
                q = y[-n:]
                x = np.log([r["K"] for r in q])
                values = np.asarray([v(r) for r in q])
                err = np.asarray([r[sekey] for r in q])
                w = x-x.mean()
                w /= w@w
                slope = w@values
                mcse = np.linalg.norm(w*err)
                yield dict(case=case,lam=lam,start=start,quantity=qty,cells=n,
                           primary=int(n==4 and lam==0. and qty!="low_raw"),K_min=q[0]["K"],
                           intercept=values.mean()-slope*x.mean(),target=target,
                           slope=slope,mcse=mcse,gap=slope-target,z=(slope-target)/mcse)


def quality(errors):
    groups = defaultdict(list)
    for y in errors:
        groups[y["K"],y["outcome"],y["method"]].append(y)
    for (K,clock,method),v in groups.items():
        row = dict(K=K,outcome=clock,method=method,cells=len(v))
        for q in ("mean","var","lap1","lap2"):
            relative = np.array([a[q+"_rel"] for a in v])
            gap = np.array([a[q+"_gap"] for a in v])
            z = np.array([a[q+"_z"] for a in v])
            row.update({q+"_bias":gap.mean(),q+"_mae":np.abs(gap).mean(),
                        q+"_relative_mae":np.abs(relative).mean(),q+"_rms_z":np.sqrt((z*z).mean())})
        yield row


def compare_centers(series):
    for case,lam,s in series:
        if s!="center":
            continue
        lower = {r["K"]:r for r in series[case,lam,"high"]}
        for v in series[case,lam,s]:
            h = lower[v["K"]]
            for col in ("raw","adjusted"):
                q = v[col]/h[col]
                err = np.hypot(v[col+"_se"],q*h[col+"_se"])/h[col]
                yield dict(case=case,lam=lam,K=v["K"],estimator=col,
                           ratio=q,mcse=err,target=v["leading"]/h["leading"],
                           difference=q-v["leading"]/h["leading"])


def plans():
    index = defaultdict(dict)
    with (OUT/"forecast.csv").open() as f:
        for v in csv.DictReader(f):
            k = (v.pop("case"),int(v.pop("K")),float(v.pop("lam")),v.pop("start"))
            method = v.pop("method")
            index[k][method] = {a:float(b) for a,b in v.items() if b}
    return index


def main():
    cfg,cells = design()
    index = plans()
    clocks,errors,loc = [],[],[]
    series,scales = defaultdict(list),{}
    with np.load(OUT/"paths.npz",allow_pickle=False) as path:
        if tuple(path["events"])!=EVENTS or tuple(path["first"])!=FIRST:
            raise ValueError("unknown fields")
        for c in cells:
            y = index[c.case,c.K,c.lam,c.start]
            a,b,v = score(cfg,c,y,load(path,c))
            scales[c.case] = coefficients(c.rule,c.service)
            clocks.extend(a)
            errors.extend(b)
            loc.append(v)
            series[c.case,c.lam,c.start].append(v)
    table(OUT/"census.csv",clocks)
    table(OUT/"scores.csv",errors)
    table(OUT/"corrections.csv",loc)
    table(OUT/"quality.csv",quality(errors))
    table(OUT/"slopes.csv",slopes(series,scales))
    table(OUT/"ratios.csv",compare_centers(series))


if __name__=="__main__":
    main()
