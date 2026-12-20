"""Evaluate all fixed H2a-c horizons. No fitting on the histories."""
from __future__ import annotations

import csv
from math import sqrt,log

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr,ndtri,gammainc,gammaincinv

from genesis.audience import mix_integral,label_test
from .audience_plan import OUT,bias_forecast,cases
from .audience_sample import ARMS,load
from .common import table

QUANTILES = np.array([.001,.005,.01,.025,.05,.1,.2,.3,.4,.5,.6,.7,.8,.9,.95,.975,.99,.995,.999])


def prescribed():
    out = {}
    for fname,key in (("forecasts",None),("visible","label"),("uncorrected","raw")):
        with (OUT/(fname+".csv")).open(encoding="utf8") as f:
            for r in csv.DictReader(f):
                out[r["case"],int(r["T"]),key or r["observable"]] = r
    return out


def errors(values,forecast):
    """Equal-stratum accuracy or difference, iid within arms."""
    n = values.shape[1]
    means = values.mean(axis=1)
    se = np.sqrt(values.var(axis=1,ddof=1).sum()/n)/2
    y = means.mean()
    return dict(value=y,mcse=se,forecast=forecast,error=y-forecast,
                z=(y-forecast)/se if se else None,outside=int(abs(y-forecast)>1.96*se))


def law(cell,obs,f,arm):
    """Mean, variance, CDF and a selection of pre-chosen quantiles."""
    df = cell.model.k-1
    if obs=="label":
        v = f[arm+"_scale"]
        return (v*df,2*df*v**2,lambda z:gammainc(df/2,max(0.,z)/(2*v)),
                2*v*gammaincinv(df/2,QUANTILES))
    if arm=="alt" and cell.direction>0 and not cell.offset:
        v = f["strength"]
        def cdf(z):
            return mix_integral(z,v,df)
        high = 10+2*v*gammaincinv(df/2,.999999)
        quant = np.array([brentq(lambda x:cdf(x)-p,-10.,high) for p in QUANTILES])
        return f["alt_mean"],f["alt_variance"],cdf,quant
    mean = f.get(arm+"_mean",0.)
    return mean,1.,lambda z:ndtr(z-mean),mean+ndtri(QUANTILES)


def distribution(cell,obs,sample,f,arm):
    mu,v,cdf,quant = law(cell,obs,f,arm)
    points = np.r_[quant,[0.,f["cut"]]]
    ref = np.r_[QUANTILES,[cdf(0.),cdf(f["cut"])]]
    x = np.sort(sample)
    emp = np.searchsorted(x,points,side="right")/len(x)
    spread = np.abs(emp-ref)
    at = spread.argmax()
    dkw = sqrt(log(40)/(2*len(x)))
    i = [3,9,15]
    lo,mid,hi = np.quantile(x,QUANTILES[i])
    return dict(arm=arm,mean=x.mean(),mean_prediction=mu,variance=x.var(ddof=1),
                variance_prediction=v,mcse=x.std(ddof=1)/sqrt(len(x)),
                q025=lo,q500=mid,q975=hi,p025=quant[3],p500=quant[9],p975=quant[15],
                D=spread[at],scale=dkw,above=int(spread[at]>dkw),
                argmax=points[at],empirical=emp[at],predicted=ref[at])


def group(cell):
    return dict(case=cell.name(),design="prepare" if cell.offset else (
        "within" if cell.direction>0 else "across"),k=cell.model.k,K=cell.K,replicates=cell.n)


def memberships(cell,data):
    const = cell.model.constants()
    for ai,arm in enumerate(ARMS):
        for j,T in enumerate(cell.checks):
            a = {k:v[:,j] for k,v in data[ai].items()}
            lag = a["mean_lag"]
            target = ((cell.model.k-1)*const["lag"]
                      if (arm=="alt" and cell.direction<0 and not cell.offset) else None)
            n = a["winners"]
            live = a["alive"]
            yield dict(**group(cell),arm=arm,T=T,density=n.mean()/cell.K,
                       mean_min=a["minimum"].mean()/cell.K,extinct=(n==0).sum(),
                       all_labels=(live==cell.model.k).sum(),one_label=(live==1).sum(),
                       labels=live.mean(),contrast=a["contrast"].mean(),lag=lag.mean(),
                       lag_mcse=lag.std(ddof=1)/sqrt(cell.n),stationary_lag=target)


def score_cells(cell):
    for T in cell.aggregate:
        for obs in ("ticket","people"):
            yield T,obs,cell.obs_prediction(T,obs)
        if cell.direction<0 and not cell.offset:
            yield T,"raw",bias_forecast(cell,T)
    for T in cell.labels:
        yield T,"label",label_test(cell.model,T)


def evaluate():
    truth = prescribed()
    scores,pairs,distrib,census,decisions = [],[],[],[],[]
    for cell in cases()[1]:
        data = [load(cell,arm) for arm in ARMS]
        success = {}
        pred = {}
        census.extend(memberships(cell,data))
        for T,key,f in score_cells(cell):
            r = truth.pop((cell.name(),T,key))
            for name,value in f.items():
                if not np.isclose(float(r[name]),value,rtol=1.e-9,atol=1.e-13):
                    raise ArithmeticError(f"forecast mismatch {cell.name()} {T} {key} {name}")
            j = cell.checks.index(T)
            field = "contrast" if key=="label" else key
            sample = np.array([a[field][:,j] for a in data])
            base = dict(**group(cell),T=T,observable=key)
            for a,v in zip(ARMS,sample):
                distrib.append(dict(**base,**distribution(cell,key,v,f,a)))
            d = f.get("direction",cell.direction)
            sel = d*(sample-f["cut"])>0
            decisions.append(np.packbits(sel.ravel(),bitorder="little"))
            hit = np.stack([~sel[0],sel[1]]).astype(float)
            spec,sens = hit.mean(1)
            scores.append(dict(**base,cut=f["cut"],direction=d,
                               **errors(hit,f["accuracy"]),specificity=spec,sensitivity=sens,
                               pred_specificity=f["specificity"],pred_sensitivity=f["sensitivity"]))
            success[T,key] = hit
            pred[T,key] = f["accuracy"]
        for T in cell.aggregate:
            for a,b in (("ticket","people"),("people","raw")):
                if (T,b) in success:
                    diff = success[T,a]-success[T,b]
                    pairs.append(dict(**group(cell),T=T,gain=a+"_minus_"+b,
                                      improve=(diff>0).mean(),worsen=(diff<0).mean(),
                                      **errors(diff,pred[T,a]-pred[T,b])))
        print(cell.name(),flush=True)
    if truth:
        raise ArithmeticError("unscored rows")
    for name,x in (("scores",scores),("paired",pairs),("distributions",distrib),
                   ("census",census)):
        table(OUT/(name+".csv"),x)
    np.savez_compressed(OUT/"decisions.npz",bits=np.concatenate(decisions),
                        offsets=np.cumsum([0,*map(len,decisions)]))


if __name__=="__main__":
    evaluate()
