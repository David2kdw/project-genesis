"""H3d. All prescribed contrasts, graph diagnostics and forecast errors."""
from __future__ import annotations

import csv

import numpy as np

from genesis.regular import GRAPHS,KAPPA,contribution,adjacency,groups
from genesis.traffic import Blind,rates
from .common import table
from .regular import FIELDS
from .regular_plan import OUT,RAW,design

SAVED = [120,400,620,1536,2048]


def se(z):
    return z.std(ddof=1)/np.sqrt(len(z)) if len(z)>1 else None


def mean(z):
    return z.mean() if len(z) else None


def clique(g,h):
    x = h>0
    if g=="triples":
        return x.reshape(*x.shape[:-1],12,3).any(-1).sum(-1)
    if g=="squares":
        return x.reshape(*x.shape[:-1],9,2,2).sum(-1).max(-1).sum(-1)
    raise ValueError("graph name")


def load(cfg,c):
    with np.load(RAW/(c.name()+".npz"),allow_pickle=False) as f:
        if tuple(f["fields"])!=FIELDS:
            raise ArithmeticError("unexpected columns")
        raw,x,h = f["raw"],f["labels"],f["first"]
    t = np.array(cfg["time"])
    d = {k:raw[...,j] for j,k in enumerate(FIELDS)}
    if (raw.shape!=(c.n,len(t),len(FIELDS)) or x.shape!=(c.n,len(t),2,36)
        or h.shape!=(c.n,2) or np.any(d["time"]!=t) or np.any(x[:,:,0].sum(-1)!=d["active"])
        or np.any(x[:,:,1].sum(-1)!=d["current"]) or np.any(x[:,0,1]!=c.initial()[0])
        or np.any(np.diff(x[:,:,0]>0,axis=1)&(x[:,1:,0]>0))
        or np.any((d["active"]==0)!=((h[:,1,None]>=0)&(h[:,1,None]<=t)))
        or np.any((20*d["active"]<3*c.K)&((h[:,0,None]<0)|(h[:,0,None]>t)))):
        raise ArithmeticError("counts, threshold or label loss")
    return raw,d,x,h


def diagnose(kind,layers,live,threshold):
    x,w = layers[live,0].astype(float),layers[live,1].astype(float)
    p,q = x/x.sum(1,keepdims=True),w/w.sum(1,keepdims=True)
    terms = contribution(kind,p,q)
    e = KAPPA+sum(terms)
    if not np.allclose(e,((p@adjacency(kind))*q).sum(1),rtol=0,atol=1.e-12):
        raise ArithmeticError("decomposition inconsistent")
    block,pos,neg = terms if kind=="squares" else (terms[0],np.zeros(len(p)),np.zeros(len(p)))
    Q = KAPPA+sum(contribution(kind,p,p))
    G = Q-.5*np.abs(p-q).sum(1)**2
    result = dict(exposure=mean(e),exposure_mcse=se(e),Q=mean(Q),potential=mean(G),
                  block=mean(block),positive=mean(pos),within=mean(neg),
                  exceed=(e>=threshold).sum(),hhi=mean((p*p).sum(1)),
                  signed=mean(p@groups(kind)))
    if kind=="squares":
        y = 6*np.sqrt(np.maximum(0,contribution(kind,p,p)[1]))
        result.update(imbalance=mean(y),imbalance_square=mean(y*y))
    else:
        result.update(imbalance=None,imbalance_square=None)
    return result


def process(cfg,c,rows,archive):
    raw,d,x,first = load(cfg,c)
    a,b = rates(cfg["rule"])
    threshold = Blind().boundary(a).slope/b
    w = clique(c.kind,x[:,:,0])
    if np.any(np.diff(w,axis=1)>0):
        raise ArithmeticError("lost labels reintroduced")
    archive[c.name()+"_raw"] = raw
    archive[c.name()+"_labels"] = x[:,[cfg["time"].index(t) for t in SAVED],0].copy()
    archive[c.name()+"_events"] = first
    for i,t in enumerate(cfg["time"]):
        v = {key:y[:,i] for key,y in d.items()}
        live = v["active"]>0
        hit = 20*v["active"]>=3*c.K
        n = v["active"]/c.K
        ok = (first[:,0]<0)|(first[:,0]>t)
        r = (x[:,i,0]>0).sum(-1)
        rows.append(dict(graph=c.kind,K=c.K,tilt=c.tilt,t=t,n=c.n,high=hit.sum(),rate=hit.mean(),
                         mcse=se(hit),alive=live.sum(),never_low=ok.sum(),
                         density=n.mean(),density_mcse=se(n),labels=r.mean(),
                         clique=w[:,i].mean(),enough=(w[:,i]>=13).sum(),
                         high_few=(hit&(w[:,i]<13)).sum(),
                         pairs=v["pairs"].mean()/c.K,matched=v["visible"].mean()/c.K,
                         viable=v["viable"].mean()/c.K,
                         **diagnose(c.kind,x[:,i],live,threshold)))


def compare(cfg,index):
    def diff(a,b):
        return dict(left=a["graph"],tilt=a["tilt"],K=a["K"],right=b["graph"],
                    control=b["tilt"],control_K=b["K"],t=a["t"],lhs=a["rate"],rhs=b["rate"],
                    gap=a["rate"]-b["rate"],mcse=np.hypot(a["mcse"],b["mcse"]),
                    density=a["density"]-b["density"],
                    density_mcse=np.hypot(a["density_mcse"],b["density_mcse"]))
    for t in cfg["time"]:
        for K in cfg["K"]:
            yield diff(index["squares",K,"zero",t],index["triples",K,"zero",t])
        for K in [2880,36864000]:
            yield diff(index["squares",144000,"zero",t],index["squares",K,"zero",t])
        for K in cfg["tilt_K"]:
            for g in GRAPHS:
                for arm in cfg["tilts"][g]:
                    yield diff(index[g,K,arm,t],index[g,K,"zero",t])
            yield diff(index["squares",K,"five",t],index["squares",K,"past",t])


def score(cfg,index):
    with (OUT/"forecast.csv").open() as f:
        for row in csv.DictReader(f):
            t,K = int(row["t"]),int(row["K"])
            g = row["graph"]
            r = index[g,K,"zero",t]
            x,l = float(row["proxy"]),row["linear"]
            err = np.hypot(r["mcse"],float(row["mcse"]))
            yield dict(graph=g,K=K,t=t,value=r["rate"],mcse=r["mcse"],
                       linear=float(l) if l else None,
                       linear_error=float(l)-r["rate"] if l else None,
                       proxy=x,proxy_error=x-r["rate"],combined=err,
                       proxy_density=float(row["density"]),density=r["density"],
                       density_gap=float(row["density"])-r["density"])


def main():
    cfg,cells = design()
    rows,archive = [],{}
    for c in cells:
        process(cfg,c,rows,archive)
    index = {(r["graph"],r["K"],r["tilt"],r["t"]):r for r in rows}
    table(OUT/"census.csv",rows)
    table(OUT/"primary.csv",[r for r in rows if r["t"]==cfg["primary"] and r["tilt"]=="zero"])
    table(OUT/"contrasts.csv",compare(cfg,index))
    scores = list(score(cfg,index))
    table(OUT/"scores.csv",scores)
    summary = []
    for kind in (*GRAPHS,"both"):
        for cut in (0,144000):
            v = [r for r in scores if (kind=="both" or r["graph"]==kind)
                 and r["t"]==cfg["primary"] and r["K"]>=cut]
            for method in ("linear","proxy"):
                gap = np.array([r[method+"_error"] for r in v])
                summary.append(dict(graph=kind,min_K=cut,method=method,cells=len(v),
                                    mean=gap.mean(),mae=np.abs(gap).mean(),
                                    maximum=np.abs(gap).max(),rmse=np.sqrt((gap*gap).mean())))
    table(OUT/"quality.csv",summary)
    np.savez_compressed(OUT/"paths.npz",fields=FIELDS,times=cfg["time"],label_dates=SAVED,
                        events=["low","extinct"],**archive)


if __name__=="__main__":
    main()
