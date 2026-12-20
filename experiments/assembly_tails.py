"""G-repeat. Replication, extreme histories and design-exact one-use checks."""
from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from math import ceil, hypot, sqrt
from time import monotonic

import numpy as np

from genesis.randomness import stream
from .assembly import as_dict, columns, simulate
from .assembly_panel import design, OUT
from .assembly_score import rows
from .common import table

SEED = 40382671001
BLOCK = 256
SUBSETS = {26:("many","biased","first_blank","loss","marginal","four"),
           22:("first_blank","loss","marginal")}


def terms(c,value,limit):
    p = c.rule
    a = p.reset*(p.same-p.base)
    b = -a/(p.d-1)
    pos = p.same
    neg = (1-p.same)/(p.d-1)
    va = p.reset*(pos*(1-p.base)+(1-pos)*p.base)-a*a
    vb = p.reset*(neg*(1-p.base)+(1-neg)*p.base)-b*b
    cc = p.contact_constant()

    def process(view):
        v = as_dict(view)
        x,t = v["cross"],v["compatible"]
        y = v["positive"]-v["negative"]
        res = y-a*t-b*(x-t)
        return dict(work=y,cross=x,compatible=t,center=res,
                    center2=res**2-va*t-vb*(x-t),reuse=y*y-v["negative"]-v["positive"])

    live = value[:,3].copy()
    live[live[:,0]<0] = value[live[:,0]<0,-1]
    stats = process(live)
    q = as_dict(live)
    total = np.maximum(q["complete"]**2-q["all_square"],0.)
    matched = q["compatible_mass"]
    signed = (cc*(a*matched+b*(total-matched))/c.K)**2
    stats.update(signed=signed,event_residual=stats["reuse"]-signed)
    if p.reader_law is None:
        many = q["all_square"]**2-q["all_fourth"]
        shares = (2*a*a*cc**2/((p.d-1)*c.K**2))*np.maximum(0.,many)
        stats.update(shares=shares,label_residual=signed-shares,
                     mass_residual=shares-limit,overall_residual=stats["reuse"]-limit)

    observed = value[:,2].copy()
    hit = observed[:,0]>=0
    large = process(observed)
    stats["hit"] = hit.astype(float)
    stats["gain"] = large["work"]
    stats["contacts"] = large["cross"]
    stats["good"] = large["compatible"]
    S = np.where(hit,cc*as_dict(observed)["complete"]**2/c.K,1.)
    stats["normalized"] = large["work"]/S
    observed[~hit] = value[~hit,-1]
    unconditional = process(observed)
    stats["stopped_center"] = unconditional["center"]
    stats["stopped_center2"] = unconditional["center2"]
    return stats


def draw(job):
    c,offset,reference = job
    rng = stream(SEED,"G contact replication",c.name,str(offset))
    x = simulate(rng,c.rule,c.K,BLOCK,c.cap,thresholds=c.thresholds,times=[c.date],
                 placement=c.placement,wait_for_times=True)
    if np.any((x[:,2,0]<0)&(x[:,-1,1]>0)):
        raise ArithmeticError("censored history in new sample")
    return terms(c,x,reference)


def summarize(c,blocks,pred):
    order = sorted(blocks)
    n = BLOCK*len(order)
    values = {k:np.concatenate([blocks[o][k] for o in order]) for k in blocks[0]}
    if not np.array_equal(order,np.arange(0,n,BLOCK)):
        raise ArithmeticError("unexpected batch schedule")
    targets = dict(center=0.,center2=0.,stopped_center=0.,stopped_center2=0.,
                   event_residual=0.,label_residual=0.,mass_residual=0.,overall_residual=0.,
                   normalized=float(pred["root_work"]),hit=float(pred["establish"]),
                   gain_ratio=float(pred["gain"]),good_ratio=float(pred["match"]),
                   work=float(pred["fixed_work"]),cross=float(pred["fixed_cross"]),
                   compatible=float(pred["fixed_compatible"]))
    if pred["fixed_reuse"]:
        targets.update({k:float(pred["fixed_reuse"]) for k in ("reuse","signed","shares")})
    total = values["contacts"].mean()
    ratios = {k+"_ratio":values[k].sum()/values["contacts"].sum() for k in ("gain","good")}
    for k,v in ratios.items():
        values[k] = v+(values[k.split("_")[0]]-v*values["contacts"])/total
    summaries = []
    raw = []
    for metric,y in values.items():
        if not np.isfinite(y).all():
            raise ArithmeticError("invalid diagnostic")
        target = targets.get(metric)
        mean = y.mean()
        sd = y.std(ddof=1)
        se = sd/sqrt(n)
        z = (mean-target)/se if target is not None and se>0 else None
        kurt = (((y-mean)/sd)**4).mean() if sd else None
        top = ceil(n*.01)
        contribution = np.partition(y,-top)[-top:].sum()/n
        summaries.append(dict(cell=c.name,n=n,metric=metric,mean=mean,sd=sd,se=se,
                             target=target,z=z,kurtosis=kurt,top_n=top,
                             top_contribution=contribution,peak=y.max(),index=y.argmax()))
        matrix = y.reshape(-1,BLOCK)
        s1 = matrix.sum(axis=1)
        s2 = (matrix**2).sum(axis=1)
        raw.extend(dict(cell=c.name,offset=o,n=BLOCK,metric=metric,total=a,square=b)
                   for o,a,b in zip(order,s1,s2))
    y = values["reuse"]
    extremes = [dict(cell=c.name,rank=i+1,index=j,offset=j//BLOCK*BLOCK,reuse=y[j],
                     signed=values["signed"][j],work=values["work"][j],cross=values["cross"][j])
                for i,j in enumerate(np.argsort(-y,kind="stable")[:ceil(n*.01)])]
    return summaries,raw,extremes


def run(workers):
    _,cells = design()
    pred = {r["cell"]:r for r in rows("predictions")}
    work = {c:(65536 if c.power==26 else 16384) for c in cells
            if c.case in SUBSETS.get(c.power,())}
    jobs = [(c,o,float(pred[c.name]["fixed_reuse"] or 0.))
            for c,n in work.items() for o in range(0,n,BLOCK)]
    columns()
    start = monotonic()
    summaries,detail,extremes = {},{},{}
    batches = defaultdict(dict)
    with ProcessPoolExecutor(workers) as pool:
        futures = {pool.submit(draw,job):job for job in jobs}
        for i,f in enumerate(as_completed(futures),1):
            c,o,_ = futures[f]
            batches[c][o] = f.result()
            if len(batches[c])*BLOCK==work[c]:
                summaries[c],detail[c],extremes[c] = summarize(c,batches.pop(c),pred[c.name])
                print(i,len(jobs),c.name,round(monotonic()-start,1),flush=True)
    for name,data in [("replication",summaries),("replication_blocks",detail),
                      ("replication_extremes",extremes)]:
        table(OUT/(name+".csv"),(r for c in work for r in data[c]))
    pairs = {(r["cell"],r["metric"]):r for c in work for r in summaries[c]}
    contrasts = []
    for k in ("hit","gain_ratio","good_ratio","normalized","contacts"):
        a,b = pairs["biased_26",k],pairs["many_26",k]
        se = hypot(a["se"],b["se"])
        diff = a["mean"]-b["mean"]
        target = a["target"]-b["target"] if k!="contacts" else 0.
        contrasts.append(dict(metric=k,difference=diff,se=se,lower=diff-1.96*se,
                              upper=diff+1.96*se,target=target,z=(diff-target)/se))
    table(OUT/"replication_contrasts.csv",contrasts)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=1)
    run(parser.parse_args().workers)
