"""H4e. New draws only. Original control and transform flags retained."""
from __future__ import annotations

import csv
from collections import defaultdict
from math import exp,log

import numpy as np

from genesis.saddle import coefficients
from .common import table
from .discount import design,OUT,RATES
from .saddle import EVENTS,FIRST
from .saddle_plan import OUT as SINGLE
from .saddle_score import key,load,plans,se


def check(p,c):
    tag = c.name()+"_"
    data = {tag+k:p[tag+k] for k in ("events","control","first")}
    u = data[tag+"control"]
    if u.shape!=(c.n,3) or not np.isfinite(u).all():
        raise ValueError("invalid controls")
    data[tag+"control"] = u[:,0]
    low,end,y = load(data,c)
    return low,end,u


def lookup(name,**terms):
    with (SINGLE/(name+".csv")).open() as f:
        return {(v["case"],int(v["K"]),float(v["lam"]),v["start"]):v
                for v in csv.DictReader(f)
                if all(v[k]==x for k,x in terms.items())}


def effective(c,counts,model):
    low,end,u = counts
    z = coefficients(c.rule,c.service)
    for j,x in enumerate((low,end)):
        coeff = z.start_log*(c.start=="center")+j*z.end_log
        for i,s in enumerate(RATES,1):
            p = model["lap"+str(i)]
            q = s/model["units"]
            values = np.exp(-q*x)
            adjustment = u[:,i]*exp(-q*j*z.end_log*log(c.K))
            a = values-adjustment
            m,e = a.mean(),se(a)
            if m<=0. or m<=max(a)/c.n:
                raise ArithmeticError("nonpositive transform or leave-one-out estimate")
            # Delta method and leave-one-out estimates for nonlinear log bias.
            t = -log(m)/q
            replicates = -np.log((c.n*m-a)/(c.n-1))/q
            ref = -log(p)/q
            yield dict(**key(c),outcome="extinct" if j else "low",s=s,
                       target=p,raw=values.mean(),raw_se=se(values),raw_z=(values.mean()-p)/se(values),
                       control=adjustment.mean(),control_se=se(adjustment),
                       control_z=adjustment.mean()/se(adjustment),adjusted=m,adjusted_se=e,
                       adjusted_z=(m-p)/e,variance_ratio=values.var()/a.var(),
                       leading=ref,time=t,time_se=e/(q*m),residual=t-ref,coef=coeff,
                       gap=t-ref-coeff*log(c.K),delta_bias=.5*(e/m)**2/q,
                       jack_bias=(c.n-1)*(replicates.mean()-t),
                       jack_se=replicates.std()*np.sqrt(c.n-1))


def slopes(series):
    for (case,start,out,s),v in series.items():
        v = sorted(v,key=lambda r:r["K"])
        for n in (4,2,7):
            data = v[-n:]
            x = np.log([q["K"] for q in data])
            w = x-x.mean()
            w /= w@w
            y = np.array([q["residual"] for q in data])
            slope = w@y
            mcse = np.linalg.norm(w*[q["time_se"] for q in data])
            coeff = data[-1]["coef"]
            yield dict(case=case,start=start,outcome=out,s=s,cells=n,min_K=data[0]["K"],
                       main=int(n==4),target=coeff,slope=slope,gap=slope-coeff,mcse=mcse,
                       z=(slope-coeff)/mcse,jack_bias=w@[q["jack_bias"] for q in data])


def main():
    _,cells = design()
    model,previous = plans(),lookup("corrections")
    transforms = lookup("scores",outcome="low",method="projection")
    series,controls,clocks = defaultdict(list),[],[]
    with np.load(OUT/"paths.npz",allow_pickle=False) as p:
        if tuple(p["events"])!=EVENTS or tuple(p["first"])!=FIRST or tuple(p["scaled"])!=RATES:
            raise ValueError("unexpected trial fields")
        for c in cells:
            record = check(p,c)
            k = (c.case,c.K,c.lam,c.start)
            index = previous[k]
            old = float(index["control_z"])
            low,_,u = record
            noise = u[:,0]
            controls.append(dict(**key(c),selected=int(abs(old)>1.96),
                                 old_n=int(index["n"]),old_z=old,old_control=float(index["control"]),
                                 old_se=float(index["control_se"]),control=noise.mean(),
                                 mcse=se(noise),z=noise.mean()/se(noise),raw=low.mean(),
                                 raw_se=se(low),adjusted=(low-noise).mean(),adjusted_se=se(low-noise),
                                 adjusted_change=(low-noise).mean()-float(index["adjusted"]),
                                 change_se=np.hypot(se(low-noise),float(index["adjusted_se"]))))
            for v in effective(c,record,model[k]["projection"]):
                y = v["outcome"]=="low"
                v["selected"] = int(y and v["s"]==.5 and k==("again",125000000,0.,"high"))
                v["old_z"] = float(transforms[k]["lap"+("1" if v["s"]==.1 else "2")+"_z"]) if y else None
                clocks.append(v)
                if not c.lam:
                    series[c.case,c.start,v["outcome"],v["s"]].append(v)
    if sum(v["selected"] for v in controls)!=8 or sum(v["selected"] for v in clocks)!=1:
        raise ValueError("selection differs from plan")
    table(OUT/"controls.csv",controls)
    table(OUT/"clocks.csv",clocks)
    table(OUT/"slopes.csv",slopes(series))


if __name__=="__main__":
    main()
