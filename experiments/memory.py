"""B4e: evaluate capability labels as a predictive state on fresh histories."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path

import numpy as np

from genesis.cohorts import Cohorts
from genesis.measure import classify
from genesis.policies import Habitat

from .common import read,table

GROUPS=((128,.01),(128,.12),(128,.8),(512,.12))
MODELS={"now":("now",),"past":("now","past"),"time":("now","time"),
        "time_past":("now","time","past"),"size":("now","time","size"),
        "size_past":("now","time","size","past")}
DIMS=dict(now=5,past=5,time=4,size=4)
SYMBOLS=("absent","neither","P","M","PM")


def simulate(job):
    j,batch=job
    k,q=GROUPS[j]
    cfg=read("configs/evolution.json")
    h=Habitat.from_dict(cfg["habitat"])
    h=replace(h,capacity=k,rule=replace(h.rule,switch=q))
    sim=Cohorts(h,954000+1000*j+batch,256,"held_out")
    symbols=np.empty((30,sim.worlds),dtype=np.int8)
    count=np.empty_like(symbols,dtype=np.int32)
    for b in range(30):
        summary={k:np.zeros(sim.worlds) for k in cfg["thresholds"]}
        for t in range(12):
            data=sim.step().values
            for key in summary:
                summary[key]+=data[key]
        count[b]=data["next_n"]
        live=count[b]>0
        flags=classify({k:v/12 for k,v in summary.items()},live,cfg["thresholds"])
        symbols[b]=live.astype(int)+flags["P"]+2*flags["M"]
    return symbols,count


def code(features,columns):
    out=features[columns[0]].astype(np.int64)
    for name in columns[1:]:
        out=DIMS[name]*out+features[name]
    return out


def inputs(symbols,count,k):
    current=symbols[1:-1]
    previous=symbols[:-2]
    band=np.searchsorted([5,10,20],np.arange(2,30))
    bins=np.searchsorted([.1,.3,.6],count[1:-1]/k)
    return dict(now=current,past=previous,time=band[:,None],size=bins),symbols[2:]


def ratio(numerator,denominator):
    """Ratio of sums with a world-level delta-method uncertainty."""
    mean=numerator.mean()/denominator.mean()
    influence=(numerator-mean*denominator)/denominator.mean()
    return mean,influence.std(ddof=1)/np.sqrt(len(influence))


def fit_predict(columns,features,target):
    idx=code(features,columns)
    cells=int(np.prod([DIMS[name] for name in columns]))
    train=idx[:,:4096].ravel()
    y=target[:,:4096].ravel()
    raw=np.bincount(train*5+y,minlength=cells*5).reshape(cells,5)
    seen=raw.sum(axis=1)>0
    distribution=(raw+.5)/(raw.sum(axis=1,keepdims=True)+2.5)
    # All cells starting with a vacant current symbol absorb deterministically.
    distribution[:cells//5]=[1.,0.,0.,0.,0.]
    val=idx[:,4096:]
    valid=features["now"][:,4096:]>0
    p=distribution[val,target[:,4096:]]
    if np.any(p<=0):
        raise ArithmeticError("unreachable held-out event")
    losses=-np.log(p)*valid
    unseen=1-seen[val][valid].mean()
    return distribution,losses.sum(axis=0),unseen


def evaluate(j,arrays,tables):
    k,q=GROUPS[j]
    info=dict(capacity=k,q=q)
    symbols=np.concatenate([x[0] for x in arrays],axis=1)
    count=np.concatenate([x[1] for x in arrays],axis=1)
    if np.any((symbols[:-1]==0)&(symbols[1:]!=0)):
        raise ArithmeticError("unintended revival")
    f,target=inputs(symbols,count,k)
    denom=(f["now"][:,4096:]>0).sum(axis=0)
    losses={}
    for name,cols in MODELS.items():
        matrix,y,unseen=fit_predict(cols,f,target)
        loss,se=ratio(y,denom)
        losses[name]=y
        tables["scores"].append(dict(**info,model=name,worlds=4096,
             predictions=denom.sum(),mean_loss=loss,mcse=se,unseen=unseen))
        if name=="now":
            simple=matrix
            for i,row in enumerate(simple):
                tables["transitions"].append(dict(**info,current=SYMBOLS[i],
                                                  **dict(zip(SYMBOLS,row))))
    for smaller,larger in (("now","past"),("time","time_past"),("size","size_past"),
                           ("now","time"),("time","size")):
        delta,se=ratio(losses[smaller]-losses[larger],denom)
        tables["improvement"].append(dict(**info,base=smaller,extended=larger,
                                         reduction=delta,mcse=se))
    for b in range(4,30):
        true=np.bincount(symbols[b,4096:],minlength=5)/4096.
        prediction=true.copy() if b==4 else prediction@simple
        tables["propagation"].append(dict(**info,step=(b+1)*12,active=1-true[0],
                    active_forecast=1-prediction[0],pm=true[4],pm_forecast=prediction[4],
                    total_variation=.5*abs(true-prediction).sum()))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    tables={k:[] for k in ("scores","transitions","improvement","propagation")}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for j in range(len(GROUPS)):
            arrays=list(pool.map(simulate,[(j,b) for b in range(32)]))
            evaluate(j,arrays,tables)
    for name,rows in tables.items():
        table(Path("results/memory")/(name+".csv"),rows)


if __name__=="__main__":
    main()
