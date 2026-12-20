"""Conditional Monte Carlo errors for the fixed 97-checkpoint comparison."""
from __future__ import annotations

from collections import defaultdict
import numpy as np

from .balance import design,OUT,RAW
from .common import table
from .diversity import FIELDS,EVENTS


def errors(x):
    """Rows share one checkpoint, columns are independent replicate numbers."""
    n,r = x.shape
    return np.sqrt(x.var(axis=1,ddof=1).mean()/(r*n)),(
        x.mean(1).std(ddof=1)/np.sqrt(n) if n>1 else None)


def load(cfg,c):
    with np.load(RAW/f"{c.i}.npz",allow_pickle=False) as f:
        if (tuple(f["fields"])!=FIELDS or tuple(f["events"])!=EVENTS
            or list(f["arms"])!=cfg["arms"]):
            raise ArithmeticError("unexpected schema")
        z,hit,v = f["obs"],f["passage"],f["final"]
    d = dict(zip(FIELDS,z.transpose(3,0,1,2)))
    if (z.shape!=(len(cfg["arms"]),cfg["n"],len(cfg["times"]),len(FIELDS))
        or hit.shape!=(*z.shape[:2],len(EVENTS)) or v.shape!=(*z.shape[:2],2,c.r)
        or not np.isfinite(z).all() or np.any(d["time"]!=cfg["times"]) or d["own"].any()
        or d["lost"].any() or np.any(d["active"][...,-1]!=v[:,:,0].sum(-1))
        or np.any(d["expected"][1,:,0]!=d["expected"][4,:,0])
        or np.any(np.diff(d["labels"],axis=2)>0)):
        raise ArithmeticError("balance sample inconsistency")
    keys = ("active","labels","area","pairs","visible")
    return tuple(d[k] for k in keys),hit,v


def group(rows,cfg,r,q):
    K = cfg["base"]*cfg["multiplier"]
    arms = cfg["arms"]
    n,_,rep,_ = q["active"].shape
    pairs = [(arm,"unaltered") for arm in arms[1:]] + [
        ("current","previous"),("mirror","previous"),("current","mirror"),("both","current")]
    for j,t in enumerate(cfg["times"]):
        a = q["active"][...,j]
        label = q["labels"][...,j]
        high = (20*a>=3*K).astype(float)
        for i,key in enumerate(arms):
            h = high[:,i]
            m,u = errors(h)
            y = a[:,i]/K
            sd,su = errors(y)
            rows["census"].append(dict(r=r,t=t,arm=key,starts=n,draws=n*rep,
                high=int(h.sum()),rate=h.mean(),conditional=m,across=u,
                extinct=(y==0).sum(),density=y.mean(),density_conditional=sd,density_across=su,
                labels=label[:,i].mean(),visible=q["visible"][:,i,:,j].mean()/K,
                pairs=q["pairs"][:,i,:,j].mean()/K,mean_activity=q["area"][:,i,:,j].mean()/(t*K)))
        for left,right in pairs:
            l,h = arms.index(left),arms.index(right)
            gap = high[:,l]-high[:,h]
            den = (a[:,l]-a[:,h])/K
            m,u = errors(gap)
            md,ud = errors(den)
            rows["contrasts"].append(dict(r=r,t=t,left=left,right=right,starts=n,draws=n*rep,
                difference=gap.mean(),conditional=m,across=u,density=den.mean(),
                density_conditional=md,density_across=ud))


def main():
    cfg,cells = design()
    rows = defaultdict(list)
    keys = ("active","labels","area","pairs","visible")
    data = [load(cfg,c) for c in cells]
    q = {k:np.stack([a[0][j] for a in data]) for j,k in enumerate(keys)}
    history = np.array([c.i for c in cells])
    r = np.array([c.r for c in cells])
    K = cfg["base"]*cfg["multiplier"]
    group(rows,cfg,"all",q)
    for s in np.unique(r):
        group(rows,cfg,str(s),{k:z[r==s] for k,z in q.items()})
    for i,c in enumerate(cells):
        for j,name in enumerate(cfg["arms"]):
            a = q["active"][i,j,:,-1]
            rows["by_start"].append(dict(history=c.i,r=c.r,arm=name,n=len(a),
                high=(20*a>=3*K).sum(),extinct=(a==0).sum(),density=a.mean()/K,
                labels=q["labels"][i,j,:,-1].mean()))
    for key,v in rows.items():
        table(OUT/(key+".csv"),v)
    cube = np.stack([q[k] for k in keys],-1)
    if cube.min()<0 or cube.max()>=2**31 or (cube%1!=0).any():
        raise ArithmeticError("bad count")
    end = np.zeros((len(cells),len(cfg["arms"]),cfg["n"],2,int(max(r))),np.int32)
    for i,(_,_,z) in enumerate(data):
        end[i,:,:,:,:r[i]] = z
    np.savez_compressed(OUT/"paths.npz",history=history,r=r,times=cfg["times"],arms=cfg["arms"],
                        fields=keys,data=cube.astype(np.int32),events=EVENTS,
                        passage=np.stack([a[1] for a in data]),final=end)


if __name__=="__main__":
    main()
