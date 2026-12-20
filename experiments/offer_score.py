"""Score all F5a predictions using the committed coefficients and complete paths."""
from __future__ import annotations

import csv
from math import sqrt

import numpy as np

from .common import table
from .offer_forecast import PATH, specifications
from .offer_sample import key, CHECKS


def endpoints(spec):
    with np.load(PATH/(key(spec)+".npz"),allow_pickle=False) as data:
        duration,trace = data["duration"],data["census"].astype(np.int64)
        if not np.array_equal(CHECKS,data["checks"]):
            raise ValueError("wrong sample schedule")
    H = 1 << (spec[3]//2)
    m = trace.sum(axis=(2,3,4))
    if len(m)!=spec[-1] or np.any(trace<0) or np.any(m>H**2) or np.any(duration<1):
        raise ValueError("invalid archive")
    if not np.array_equal(m>0,duration[:,None]>CHECKS*H):
        raise ValueError("activity after extinction")
    return duration,trace


def summarize(spec, forecast):
    arm,error,opening,power,n = spec
    K=1<<power
    H=sqrt(K)
    if (forecast["panel"],float(forecast["error"]),forecast["opening"],int(forecast["power"]),
            int(forecast["replicates"]))!=spec or int(forecast["K"])!=K:
        raise ArithmeticError("forecast changed")
    duration,trace = endpoints(spec)
    x = duration/H
    mu = x.mean()
    s = x.std(ddof=1)
    se = s/sqrt(n)
    target = float(forecast["target"])
    corrected = float(forecast["correction"])
    base = dict(panel=arm,error=error,opening=opening,power=power,K=K,n=n)
    q10,q25,q50,q75,q90 = np.quantile(x,[.10,.25,.5,.75,.9])
    result = dict(**base,raw_mean=duration.mean(),minimum=duration.min(),maximum=duration.max(),
                  q10=q10,q25=q25,median=q50,q75=q75,q90=q90,mean=mu,sd=s,se=se,
                  target=target,target_sd=float(forecast["sd"]),delta=mu-target,
                  rel=mu/target-1,z=(mu-target)/se,miss=int(abs(mu-target)>1.96*se),
                  cv=s/mu,corrected=corrected,rel_corr=mu/corrected-1,
                  scale_gap=float(forecast["odd_gap"])*H)
    snapshots=[]
    for t, z in zip(CHECKS,trace.transpose(1,0,2,3,4)):
        m=z.sum(axis=(1,2,3))
        w=2*z[:,0].sum(axis=(1,2))-m
        r=2*z[:,:,0].sum(axis=(1,2))-m
        matches=z[:,0,0].sum(axis=1)+z[:,1,1].sum(axis=1)
        ok=m>0
        columns=dict(live=ok,activity=m/H,weight_abs=np.abs(w)/H,bias=w/np.maximum(1,m),
                     abs_bias=np.abs(w)/np.maximum(1,m),read_bias=r/np.maximum(1,m),
                     sign_compatible=matches/np.maximum(1,m))
        row=dict(**base,scaled_time=t,at_risk=ok.sum())
        for name,a in columns.items():
            row[name]=a.mean()
            row["se_"+name]=a.std(ddof=1)/sqrt(n)
        row["live_abs"]=abs(w[ok]/m[ok]).mean() if ok.any() else ""
        row["live_activity"]=m[ok].mean()/H if ok.any() else ""
        snapshots.append(row)
    return result,snapshots


def run():
    with (PATH/"predictions.csv").open() as f:
        forecast=list(csv.DictReader(f))
    results, profiles = [], []
    for spec, row in zip(specifications(),forecast,strict=True):
        result, data = summarize(spec,row)
        results.append(result)
        profiles.extend(data)
    table(PATH/"scores.csv",results)
    table(PATH/"profiles.csv",profiles)


if __name__=="__main__":
    run()
