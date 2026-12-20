"""Compare G3 with the saved prediction intervals. All hits use observed denominators."""
from __future__ import annotations

from collections import defaultdict
import csv
from math import hypot,sqrt

import numpy as np

from .common import table
from .recovery import design,OBS,OUT
from .recovery_sample import load


def rows(name):
    with (OUT/(name+".csv")).open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f))


def measure(c,setting,method,name,y,estimate):
    y = np.asarray(y,dtype=float)
    low = high = None
    if estimate is not None:
        low,high = (map(float,estimate) if isinstance(estimate,tuple)
                    else [float(estimate)]*2)
    mean = se = error = flag = z = median = top = peak = None
    if len(y):
        mean = y.mean()
        median,top = np.quantile(y,[.5,.99])
        peak = y.max()
        if len(y)>1:
            se = y.std(ddof=1)/sqrt(len(y))
        if low is not None:
            error = mean-min(high,max(low,mean))
            if se is not None:
                flag = int(abs(error)>1.96*se)
                if se>0:
                    z = error/se
    return dict(**c.keys(),setting=setting,method=method,metric=name,count=len(y),
                mean=mean,se=se,median=median,q99=top,maximum=peak,lo=low,hi=high,
                outside=error,z=z,flag=flag)


def time_scores(c,data,pred):
    q = {k:np.where(data["time"][:,4]<0,v[:,-1],v[:,4]) for k,v in data.items()}
    cross,good = q["cross"],q["compatible"]
    size = q["complete"]/c.H
    w = q["positive"]-q["negative"]
    n = q["positive"]+q["negative"]
    for entry in pred:
        for name,v in (("active_j",size),("tilted",np.exp(-.25*size)),("cross",cross),
                ("compatible",good),("gain",w),("reuse",w**2-n)):
            yield measure(c,"date",entry["method"],name,v,entry[name] or None)


def hit_scores(c,data,pred,i):
    label = OBS[i]
    if int(pred["threshold"])!=c.targets[i] or abs(float(pred["loss"])-c.delta)>1.e-10:
        raise ArithmeticError("G3 forecast mismatch")
    hit = data["time"][:,i]>=0
    q = {k:v[hit,i] for k,v in data.items()}
    J = q["complete"]
    sq = q["all_square"]
    counts = q["later_origins"]
    nt = q["origins"]-counts
    y = q["later_count"]
    p = float(pred["hit"])
    def add(k,x,estimate=None):
        if isinstance(estimate,str):
            estimate = pred[estimate]
        return measure(c,label,"thinned",k,x,estimate)
    def bounds(k):
        return pred[k+"_low"],pred[k+"_high"]
    yield add("hit",hit,p)
    yield add("censored",(~hit)&(data["active"][:,-1]>0))
    yield add("overshoot",J/c.targets[i])
    yield add("time",q["time"])
    yield add("one_offset",q["one_offset"],bounds("offset"))
    yield add("one_origin",q["origins"]==1,bounds("origin"))
    yield add("matched",q["aligned"]==J,bounds("matched"))
    yield add("early_common",q["early_offset"]>0,"original_common")
    yield add("early_one",nt==1,"original_one")
    yield add("early_count",nt,float(pred["rate"])/p)
    yield add("loss_of_common",(q["early_offset"]>0).astype(float)-q["one_offset"])
    yield add("fraction_bad",1.-q["aligned"]/J,0.)
    yield add("late_fraction",y/J,0.)
    yield add("late_carriers",y)
    yield add("largest_late",q["later_largest"])
    yield add("oldest_late",q["later_oldest"])
    yield add("later",counts,bounds("later"))
    yield add("later_bad",counts-q["later_matched_origins"],bounds("later_bad"))
    for age in ("age4","age32","age64"):
        yield add(age,q["later_"+age],bounds(age))
    yield add("distinct",1.-sq/J**2,"distinct")
    yield add("repeated",np.maximum(0.,sq**2-q["all_fourth"])/J**4,"repeat")
    if i:
        scale = float(pred["cc"])*(J/c.H)**2
        use = q["cross"]/scale
        w = q["positive"]-q["negative"]
        n = q["positive"]+q["negative"]
        yield add("normalized_cross",use,"distinct")
        yield add("normalized_work",w/scale,c.p.gain*float(pred["distinct"]))
        yield add("normalized_reuse",(w**2-n)/scale**2,"reuse" if pred["reuse"] else None)
    if not c.stop and i:
        yield measure(c,label,"early_only","one_origin",q["origins"]==1,pred["original_one"])
        yield measure(c,label,"early_only","one_offset",q["one_offset"],pred["original_common"])
        yield measure(c,label,"early_only","matched",q["aligned"]==J,1.)


def contrasts(data):
    paired = {(q["label"],q["power"],q["setting"],q["metric"],q["policy"]):q for q in data
              if q["method"]=="thinned"}
    for (label,power,s,k,policy),stop in paired.items():
        if policy!="stop" or stop["se"] is None:
            continue
        op = paired[label,power,s,k,"open"]
        if op["se"] is None:
            continue
        se = hypot(op["se"],stop["se"])
        diff = op["mean"]-stop["mean"]
        low = high = None
        if stop["lo"] is not None and op["lo"] is not None:
            low = op["lo"]-stop["hi"]
            high = op["hi"]-stop["lo"]
        yield dict(label=label,power=power,setting=s,metric=k,open=op["mean"],stop=stop["mean"],
                   difference=diff,se=se,lower=diff-1.96*se,upper=diff+1.96*se,
                   expected_low=low,expected_high=high)


def errors(data):
    groups = defaultdict(list)
    for a in data:
        if a["outside"] is None:
            continue
        if a["mode"]=="fixed":
            tag = "fixed_"+a["policy"]
        else:
            tag = a["mode"]
        for power in ("all",a["power"]):
            groups[tag,power,a["setting"],a["method"],a["metric"]].append(a)
    for (tag,power,s,method,k),g in groups.items():
        diff = np.array([q["outside"] for q in g])
        top = abs(diff).argmax()
        yield dict(group=tag,power=power,setting=s,method=method,metric=k,
                   cells=len(g),mae=abs(diff).mean(),signed=diff.mean(),maximum=abs(diff[top]),
                   worst=g[top]["cell"],flags=sum(v["flag"] or 0 for v in g),
                   zero_se=sum(v["se"]==0 for v in g))


def run():
    cfg,cases = design()
    estimated = {(row["cell"],row["setting"]):row for row in rows("passage")}
    by_time = defaultdict(list)
    for r in rows("date"):
        by_time[r["cell"]].append(r)
    scores = []
    for c in cases:
        data = load(c)
        scores.extend(time_scores(c,data,by_time[c.name]))
        for i,s in enumerate(OBS[:4]):
            scores.extend(hit_scores(c,data,estimated[c.name,s],i))
    table(OUT/"scores.csv",scores)
    table(OUT/"contrasts.csv",contrasts(scores))
    table(OUT/"summary.csv",errors(scores))


if __name__=="__main__":
    run()
