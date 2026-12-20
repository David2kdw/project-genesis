"""H3b summaries, paired differences and exact per-history endpoint counts."""
from __future__ import annotations

from collections import defaultdict

import numpy as np

from .common import table
from .transfer import OUT,TRACK,design,records,summary,witness
from .transfer_sample import load

COUNTS = ("active","origins","complete","largest","aligned")


def se(x):
    return x.std(ddof=1)/np.sqrt(len(x)) if len(x)>1 else None


def starts(cfg,c):
    records_here,path,owner = records(cfg,c)
    seen = [summary(row,c.K) for row in records_here]
    data = {key:np.array([r[key] for r in seen]) for key in seen[0]}
    for f in cfg["multipliers"]:
        data[f"witness_{f}"] = np.array([witness(row,c.K,f) for row in records_here])
    if (np.any(path["time"]!=cfg["dates"]) or np.any(path["active"][:,-1]!=data["old"])
        or np.any(path["complete"][:,-1]!=data["old_complete"])
        or np.any(path["origins"][:,-1]!=data["old_origins"])
        or np.any(data["origins"]>data["old_origins"])
        or owner.shape!=(cfg["n"],len(cfg["arms"]))):
        raise ArithmeticError("archive inconsistency")
    return data,path,owner


def check(cfg,c,p,owner,d):
    a = d["active"]
    n = len(a)
    if (np.any(d["current"][...,0]!=p["active"][:,None,None]) or
        np.any(d["previous"][...,0]!=p["old"][:,None,None]) or
        np.any(d["origins"]>p["origins"][:,None,None,None]) or
        np.any(np.diff(d["origins"],axis=-1)>0) or
        np.any(a>(np.array(cfg["multipliers"])*c.K)[None,:,None,None]) or
        np.any((a[...,1:]>0)&(a[...,:-1]==0)) or
        np.any(owner>np.arange(len(cfg["arms"]))) or np.any(owner<0)):
        raise ArithmeticError("state preservation failed")
    for j,arm in enumerate(cfg["arms"]):
        for key in d:
            if np.any(d[key][:,:,j,:]!=d[key][np.arange(n),:,owner[:,j],:]):
                raise ArithmeticError(f"policy alias failed for {arm}")
        if arm=="blank" and np.any(d["sum_visible"][:,:,j]):
            raise ArithmeticError("blank access")
        if arm in ("masked","own","own_shuffle") and np.any(d["foreign"][:,:,j]):
            raise ArithmeticError("masking complete origins")
        if arm=="compatible" and np.any(d["incompatible"][:,:,j]):
            raise ArithmeticError("only compatible inputs permitted")


def contrast(named,mask,k,high,active,origins,owner,other):
    i = 0
    left,right = high[mask,i],high[mask,other]
    x,y = active[mask,i],active[mask,other]
    gap = left.astype(int)-right
    den = (x-y)/k
    ids = origins[mask,i]-origins[mask,other]
    return dict(**named,n=len(left),same_policy=(owner[mask,other]==i).sum(),
                open_high=left.sum(),other_high=right.sum(),open_rate=left.mean(),
                other_rate=right.mean(),open_extinct=(x==0).sum(),other_extinct=(y==0).sum(),
                positive=(gap>0).sum(),negative=(gap<0).sum(),difference=gap.mean(),mcse=se(gap),
                open_density=x.mean()/k,other_density=y.mean()/k,
                density_gap=den.mean(),density_mcse=se(den),
                origins_gap=ids.mean(),origins_mcse=se(ids))


def census(named,x,K,hit):
    a = x["active"]
    y = a/K
    return dict(**named,n=len(a),high=hit.sum(),rate=hit.mean(),mcse=se(hit),
                extinct=(a==0).sum(),density=y.mean(),density_mcse=se(y),
                origins=x["origins"].mean(),origin_mcse=se(x["origins"]),
                single=(x["origins"]==1).sum(),many=(x["origins"]>1).sum(),
                **{j:x[j].mean()/K for j in ("complete","aligned","largest","current",
                    "pairs","cross","foreign","foreign_matching","matched","incompatible","viable",
                    "sum_visible","sum_work","sum_advantage","sum_visits")})


def evaluate(cfg,c,rows):
    p,track,owner = starts(cfg,c)
    data = load(cfg,c)
    check(cfg,c,p,owner,data)
    cohort = dict(case=c.scenario,K=c.K)
    for h,t in enumerate(cfg["dates"]):
        avg = {k:track[k][:,h].mean() for k in TRACK if k!="time"}
        rows["pre"].append(dict(**cohort,time=t,n=cfg["n"],**avg))
    moments = {k:v.mean() for k,v in p.items()}
    errors = {k+"_mcse":se(v) for k,v in p.items()}
    rows["formation"].append(dict(**cohort,n=cfg["n"],**moments,**errors))
    if cfg["arms"][0]!="open" or cfg["cut"]!=.15:
        raise ValueError("unexpected reference or target")
    for i,f in enumerate(cfg["multipliers"]):
        k = c.K*f
        allrows = np.ones(len(owner),bool)
        common = p["full"].astype(bool)
        keep = {"all":allrows,"witness":p[f"witness_{f}"],"common":common,"rest":~common}
        for h,t in enumerate(cfg["checks"]):
            label = dict(**cohort,f=f,T=t)
            high = 20*data["active"][:,i,:,h]>=3*k
            now = data["active"][:,i,:,h]
            origins = data["origins"][:,i,:,h]
            for j,arm in enumerate(cfg["arms"]):
                values = {key:v[:,i,j,h] for key,v in data.items()}
                rows["census"].append(census(dict(**label,arm=arm),values,k,high[:,j]))
                if j:
                    for group,mask in keep.items():
                        if mask.any():
                            test = contrast(dict(**label,other=arm,group=group),
                                            mask,k,high,now,origins,owner,j)
                            rows["contrasts"].append(test)
                            if f==6 and t==1024 and arm=="own" and group=="all":
                                rows["primary"].append(test)
    return np.stack([data[key][...,-1] for key in COUNTS],-1).astype(np.int32)


def main():
    cfg,cells = design()
    rows = defaultdict(list)
    endpoints = {c.name():evaluate(cfg,c,rows) for c in cells}
    if len(rows["primary"])!=len(cells):
        raise ArithmeticError("unexpected number of primary comparisons")
    for key,v in rows.items():
        table(OUT/(key+".csv"),v)
    np.savez_compressed(OUT/"endpoints.npz",fields=COUNTS,arms=cfg["arms"],
                        f=cfg["multipliers"],**endpoints)


if __name__=="__main__":
    main()
