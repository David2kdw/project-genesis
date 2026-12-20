"""H4d. Compare a frozen deterministic transfer to censored graph histories."""
from __future__ import annotations

from collections import defaultdict

import numpy as np

from .common import table
from .critical_graphs import EVENTS,FIRST
from .critical_sample import FIELDS
from .critical_score import dist,events,load
from .establish import wilson
from .prism_plan import design,OUT
from .saddle_score import se


def measure(q,hit):
    n = len(hit)
    lo,hi = wilson(hit.sum(),n)
    p = hit.mean()
    result = dict(count=hit.sum(),rate=p,mcse=se(hit),lo=lo,hi=hi)
    for name,y in q.items():
        d = p-y
        result.update({name:y,name+"_gap":d,name+"_abs":abs(d),
                       name+"_outside":int(not lo<=y<=hi)})
    return result


def summary(census):
    groups = defaultdict(list)
    for row in census:
        profile = "border" if row["profile"]=="border" else "targeted"
        for x in (row["setting"],"both"):
            groups[profile,x,row["K"],row["units"]].append(row)
    for (kind,x,K,t),rows in groups.items():
        y = dict(family=kind,setting=x,K=K,units=t,primary=int(t==4),
                 cells=len(rows),n=sum(v["n"] for v in rows))
        for model in ("pred","linear","step"):
            if kind=="border" and model=="step":
                for a in ("bias","mae","rmse","max","outside"):
                    y[model+"_"+a] = None
                continue
            d = np.array([r[model+"_gap"] for r in rows])
            y.update({model+"_bias":d.mean(),model+"_mae":np.abs(d).mean(),
                      model+"_rmse":np.sqrt(np.mean(d*d)),model+"_max":np.max(abs(d)),
                      model+"_outside":sum(r[model+"_outside"] for r in rows)})
        yield dict(**y,rms_mcse=np.sqrt(np.mean([r["mcse"]**2 for r in rows])))


def compare(cfg,tag,c,q,x,t,s):
    model = dict(pred=float(q["prediction"]),linear=float(q["linear"]))
    step = None if q["profile"]=="border" else float(float(q["multiple"])<1)
    work = dict(id=tag,setting=float(q["setting"]),K=c.K,profile=q["profile"],n=c.n)
    history = []
    for j,h in enumerate(events(c,t,s)):
        if j==4:
            h["event"] = "half"
        history.append({**work,**h})
    census = []
    for i,(units,date) in enumerate(zip(cfg["times"],c.times)):
        u = x[:,i,0].sum(-1)
        alive = u>0
        low,end,entry = ((d>=0)&(d<=date) for d in t[:,[0,1,5]].T)
        if np.any(end==alive) or np.any(alive&(u<=c.low)&~low):
            raise ArithmeticError("snapshot/first event mismatch")
        scores = measure(model,alive)
        if step is not None:
            scores.update({k:v for k,v in measure(dict(step=step),alive).items() if k.startswith("step")})
        else:
            scores.update(step=None,step_gap=None,step_abs=None,step_outside=None)
        census.append(dict(**work,units=units,date=date,primary=int(units==4),
                           **scores,clear=(~low).sum(),clear_rate=(~low).mean(),
                           above=(u>c.low).sum(),recovered=(low&(u>c.low)).sum(),
                           entry=entry.sum(),entry_rate=entry.mean(),entry_dead=(entry&end).sum(),
                           live_outside=(alive&~entry).sum(),low_alive=(low&alive).sum(),
                           death_by_final=(alive&(t[:,1]>=0)).sum(),density=u.mean()/c.K,
                           labels=(x[:,i,0]>0).sum(1).mean(),**dist(c.model,x[:,i])))
    return census,history


def main():
    cfg,cells,index = design()
    census,history = [],[]
    with np.load(OUT/"paths.npz",allow_pickle=False) as p:
        if (tuple(p["events"])!=EVENTS or tuple(p["first_fields"])!=FIRST
            or list(p["units"])!=cfg["times"]):
            raise ValueError("unexpected observation fields")
        for tag,c in cells.items():
            data = {c.name()+"_"+key:p[tag+"_"+key] for key in (*FIELDS,"observed")}
            x,t,s = load(c,data)
            a,b = compare(cfg,tag,c,index[tag],x,t,s)
            census.extend(a)
            history.extend(b)
    table(OUT/"census.csv",census)
    table(OUT/"events.csv",history)
    table(OUT/"summary.csv",summary(census))


if __name__=="__main__":
    main()
