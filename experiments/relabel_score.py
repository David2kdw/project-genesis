"""H3e. Exposure is conditional on still having at least one user."""
from __future__ import annotations

import csv
import numpy as np

from genesis.traffic import Blind,rates
from .common import table
from .establish import wilson
from .regular import FIELDS
from .regular_plan import OUT as REGULAR
from .regular_score import diagnose,se,clique
from .relabel import OUT,design,name

PAIRS = [
    ("balanced","natural"),("flat","balanced"),("floor","natural"),
    ("members","floor"),("blocks","natural"),("balanced","members"),("balanced","blocks")
]


def summaries(path,cfg,K,arm):
    a,b = rates(cfg["rule"])
    threshold = Blind().boundary(a).slope/b
    t = np.array(cfg["time"])
    tag = name(K,arm)
    raw,x,events,m = (path[tag+"_"+k] for k in ("raw","labels","events","moves"))
    d = {k:raw[...,j] for j,k in enumerate(FIELDS)}
    active = d["active"]
    if (list(path["times"])!=cfg["time"] or tuple(path["fields"])!=FIELDS or
        np.any(d["time"]!=t) or np.any(x[:,:,0].sum(-1)!=active) or
        np.any(x[:,:,1].sum(-1)!=d["current"]) or active.shape!=(cfg["n"],len(t)) or
        np.any((active==0)!=((events[:,1,None]>=0)&(events[:,1,None]<=t))) or
        np.any((20*active<3*K)&((events[:,0,None]<0)|(events[:,0,None]>t))) or
        (arm=="natural" and np.any(m[...,0]))):
        raise ArithmeticError("archive integrity")
    labels = x[:,:,0]
    y = labels.reshape(cfg["n"],len(t),9,2,2)
    p = y.sum(-1)
    g = p.sum(-1)
    if np.any(np.diff((g>0).astype(int),axis=1)>0):
        raise ArithmeticError("block restored")
    if arm!="flat" and np.any(np.diff((p>0).astype(int),axis=1)>0):
        raise ArithmeticError("pair restored")
    if arm in ("natural","blocks") and np.any(np.diff((labels>0).astype(int),axis=1)>0):
        raise ArithmeticError("member restored")
    available = clique("squares",labels)
    for i,r in enumerate(t):
        live = active[:,i]>0
        density = active[:,i]/K
        high = density>=.15
        lo,hi = wilson(high.sum(),len(high))
        moved,area = m[:,i].T
        pooled = moved.sum()/area.sum()
        yield dict(K=K,arm=arm,t=r,n=len(high),high=high.sum(),rate=high.mean(),
                   mcse=se(high),lo=lo,hi=hi,alive=live.sum(),density=density.mean(),
                   density_mcse=se(density),never_low=((events[:,0]<0)|(events[:,0]>r)).sum(),
                   moves=moved.sum(),accepted=area.sum(),fraction=pooled,
                   fraction_mcse=se(moved-pooled*area)/area.mean(),
                   labels=(labels[:,i]>0).sum()/len(high),pairs=(p[:,i]>0).sum()/len(high),
                   blocks=(g[:,i]>0).sum()/len(high),clique=available[:,i].mean(),
                   enough=(available[:,i]>=13).sum(),high_few=(high&(available[:,i]<13)).sum(),
                   **diagnose("squares",x[:,i],live,threshold))


def compare(index,cfg):
    t = cfg["primary"]
    for K in cfg["K"]:
        for i,(l,r) in enumerate(PAIRS):
            u,v = index[K,l,t],index[K,r,t]
            p,q = u["rate"],v["rate"]
            yield dict(K=K,t=t,left=l,right=r,primary=int(i<3),lhs=p,rhs=q,gap=p-q,
                       mcse=np.hypot(u["mcse"],v["mcse"]),
                       lo=p-q-np.hypot(p-u["lo"],v["hi"]-q),
                       hi=p-q+np.hypot(u["hi"]-p,q-v["lo"]),
                       density_gap=u["density"]-v["density"],
                       density_mcse=np.hypot(u["density_mcse"],v["density_mcse"]))


def compare_proxy(index,cfg):
    with (REGULAR/"forecast.csv").open() as f:
        for row in csv.DictReader(f):
            if row["graph"]!="squares" or int(row["K"]) not in cfg["K"]:
                continue
            t,K = int(row["t"]),int(row["K"])
            if t not in cfg["time"]:
                continue
            v = float(row["proxy"])
            for arm in ("natural","balanced"):
                actual = index[K,arm,t]
                yield dict(K=K,t=t,arm=arm,proxy=v,rate=actual["rate"],
                           gap=v-actual["rate"],mcse=np.hypot(float(row["mcse"]),actual["mcse"]))


def main():
    cfg = design()
    with np.load(OUT/"paths.npz",allow_pickle=False) as path:
        census = [row for K in cfg["K"] for arm in cfg["arms"]
                  for row in summaries(path,cfg,K,arm)]
    index = {(r["K"],r["arm"],r["t"]):r for r in census}
    table(OUT/"census.csv",census)
    table(OUT/"contrasts.csv",compare(index,cfg))
    table(OUT/"proxy.csv",compare_proxy(index,cfg))


if __name__=="__main__":
    main()
