"""B4a: evolution from coin policies, interventions on reading from the start."""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
from scipy.stats import norm

from genesis.measure import LABELS,classify,history,ordering,windows
from .common import read,table
from .population import ensure_samples,groups,load_batch

MEANS=("cue_gain","record_effect","record_gain","deep_effect","deep_gain","reliance",
       "signed_reliance","record_use","sensor","signed_sensor","expected_output")
PRIMARY=("survival","occupancy")


def mean_se(x):
    if not len(x):
        return None,None
    return float(np.mean(x)),float(np.std(x,ddof=1)/np.sqrt(len(x))) if len(x)>1 else None


def collect(cfg,g,root):
    """Keep world, not world-step, as the sampling unit."""
    outcomes={}
    series={}
    sensitivity={}
    for b in range(g.batches):
        data=load_batch(g,b,root)
        n=data["next_n"]
        live=n>0
        h=dict(survival=live[-1],occupancy=n.mean(axis=0)/g.capacity,
               live_time=live.mean(axis=0),final_fraction=n[-1]/g.capacity,
               **{key:data[key].mean(axis=0) for key in MEANS},
               t60=data["n"][59]>0,t360=data["n"][359]>0,
               s60=data["signed_reliance"][59],s360=data["signed_reliance"][359])
        default=windows(data,cfg["window"])
        labels=classify(*default,cfg["thresholds"])
        if g.arm=="blind" and any(labels["M"].any(axis=0)):
            raise ArithmeticError("response to unavailable information")
        if g.arm=="short" and np.any(labels["D"]):
            raise ArithmeticError("older contribution with only one slot")
        for name,f in labels.items():
            for key,values in history(f,live).items():
                h[name+"_"+key]=values
        h.update(ordering(h["P_first"],h["M_first"]))
        for name,values in h.items():
            outcomes.setdefault(name,[]).append(values)
        idx=np.array(cfg["checkpoints"])-1
        short=dict(active=live[idx],fraction=n[idx]/g.capacity,
                   **{key:data[key][idx] for key in MEANS},
                   **{label:flags[idx] for label,flags in labels.items()},
                   **{"ever_"+label:np.maximum.accumulate(flags,axis=0)[idx]
                      for label,flags in labels.items()})
        for key,values in short.items():
            series.setdefault(key,np.zeros(len(idx)))
            series[key]+=values.sum(axis=1)
        if g.primary:
            for length in (1,12,36):
                window=default if length==cfg["window"] else windows(data,length)
                for factor in (.5,1.,2.):
                    for name,flags in classify(*window,cfg["thresholds"],factor).items():
                        sums=sensitivity.setdefault((length,factor,name),np.zeros(2))
                        sums+=[flags.any(axis=0).sum(),flags[-1].sum()]
    return {k:np.concatenate(v) for k,v in outcomes.items()},series,sensitivity


def marginal(cfg,g,arrays,series,sensitivity,tables):
    n=g.batches*g.width
    info=dict(**g.fields,worlds=n)
    for metric in (*PRIMARY,"live_time","final_fraction",*MEANS):
        m,s=mean_se(arrays[metric])
        tables["levels"].append(dict(**info,metric=metric,mean=m,mcse=s))
    for name in LABELS:
        p={"label":name}
        for tag in ("ever","end","any_loss","loss_active","recovered","fraction"):
            p[tag],p["se_"+tag]=mean_se(arrays[f"{name}_{tag}"])
        first=arrays[f"{name}_first"]
        times=first[first>0]
        lo,median,hi=(np.quantile(times,[.1,.5,.9]) if len(times) else [None]*3)
        tables["events"].append(dict(**info,**p,reached=len(times),
                                     first_p10=lo,first_median=median,first_p90=hi))
    order={name:int(arrays[name].sum()) for name in ("neither","only_p","only_m","p_first","m_first","same")}
    if sum(order.values())!=n:
        raise ArithmeticError("ordering events do not partition all trials")
    tables["order"].append(dict(**info,**order))
    early,end=arrays["t60"],arrays["t360"]
    x,z=arrays["s60"],arrays["s360"]
    if np.any(end&~early):
        raise ArithmeticError("unexpected reseeding in cohort analysis")
    stats=dict(n_early=int(early.sum()),n_late=int(end.sum()))
    for name,v in (("early",x[early]),("early_continuing",x[end]),("late",z[end]),
                   ("within",z[end]-x[end])):
        stats[name],stats["se_"+name]=mean_se(v)
    stats["composition"]=(stats["early_continuing"]-stats["early"]) if end.any() else None
    if end.any() and abs(stats["late"]-stats["early"]-stats["within"]-stats["composition"])>1e-10:
        raise ArithmeticError("decomposition mismatch")
    tables["direction"].append(dict(**info,**stats))
    for i,step in enumerate(cfg["checkpoints"]):
        tables["series"].append(dict(**info,step=step,**{k:t[i]/n for k,t in series.items()}))
    for (window,factor,label),values in sensitivity.items():
        tables["definitions"].append(dict(**info,window=window,factor=factor,label=label,
                                          ever=values[0]/n,end=values[1]/n))


def paired(g,a,b,tables):
    """Reference minus the named comparison. Shared exogenous histories only."""
    n=g.width*g.batches
    for metric in (*PRIMARY,"live_time","final_fraction","cue_gain","record_gain","deep_gain",
                   "signed_reliance","sensor","P_ever","M_ever","PM_ever","B_ever","H_ever",
                   "D_ever","PMBD_ever","PM_end"):
        x=a[metric][:n].astype(float)
        y=b[metric].astype(float)
        mean,se=mean_se(x-y)
        primary=g.primary and metric in PRIMARY
        z=norm.isf(.05/(2*8)) if primary else None
        tables["contrasts"].append(dict(**g.fields,worlds=n,metric=metric,
                  reference=x.mean(),comparison=y.mean(),paired_difference=mean,mcse=se,
                  primary=int(primary),family_lower=mean-z*se if primary else None,
                  family_upper=mean+z*se if primary else None))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    cfg=read("configs/evolution.json")
    root=ensure_samples(cfg,args.workers)
    out=Path("results/evolution")
    tables={k:[] for k in ("groups","levels","events","order","direction","series","definitions","contrasts")}
    reference={}
    for g in groups(cfg):
        h=g.habitat
        tables["groups"].append(dict(**g.fields,batch_size=g.width,batches=g.batches,
                      first_seed=g.first_seed,clock=h.clock,actual_switch=h.rule.switch,
                      writing=h.rule.write,reading=h.read,depth=h.rule.depth,readout=h.rule.readout))
        a,s,grid=collect(cfg,g,root)
        marginal(cfg,g,a,s,grid,tables)
        if g.arm=="reference":
            reference[g.capacity,g.q]=a
        else:
            paired(g,reference[g.capacity,g.q],a,tables)
    for name,rows in tables.items():
        table(out/(name+".csv"),rows)


if __name__=="__main__":
    main()
