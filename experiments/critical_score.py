"""H4b. Compare unconditional incidence, residence and delayed onset."""
from __future__ import annotations

import csv
from math import log

import numpy as np

from genesis.regular_clock import stats
from .common import table
from .critical_graphs import EVENTS,FIRST
from .critical_plan import design,MARKS,OUT
from .critical_sample import FIELDS
from .establish import wilson
from .saddle_plan import OUT as SINGLE
from .saddle_score import moments,se


def load(c,path):
    n = c.n
    k,g = c.model.k,c.model
    base = c.name()+"_"
    x,t,s,f = (path[base+key] for key in FIELDS)
    if (x.shape!=(n,len(c.times),2,k) or t.shape!=(n,len(EVENTS)) or
        s.shape!=(n,len(EVENTS),2,k) or f.shape!=(n,len(FIRST))
        or tuple(path[base+"observed"])!=c.times):
        raise ValueError("incomplete sampling")
    low,end = t[:,0,None],t[:,1,None]
    when = np.array(c.times)
    u = x.sum(-1)
    v = s.sum(-1)
    if (np.any(x<0) or np.any(s<0) or np.any(t< -1) or np.any(t==0) or np.any(s[t<0])
        or np.any(u>c.K) or np.any(v>c.K)
        or np.any(x[:,:,0]>2*x[:,:,1]) or np.any(s[:,:,0]>2*s[:,:,1])
        or np.any((u[:,:,0]==0)!=((end>0)&(end<=when)))
        or np.any((u[:,:,0]<=c.low)&((low<0)|(low>when)))
        or np.any((end>0)&((low<0)|(low>end)))
        or np.any(v[:,0,0]>c.low) or np.any(v[:,1,0])
        or np.any((v[:,0,1]<=c.low)&(t[:,0]>0))
        or np.any((v[:,1,1]<=0)&(t[:,1]>0))
        or np.any(np.diff((x[:,:,0]>0).astype(int),axis=1)>0)
        or (not g.modes and (np.any(t[:,:2]<0) or np.any(t[:,2:]>=0)))
        or (g.modes and np.any(t>c.times[-1]))):
        raise ArithmeticError("event, label or capacity inconsistency")
    initial = k*c.per
    seen,votes,first,retry,extra = f.T
    if (np.any(f<0) or np.any(seen>initial) or np.any(votes>2*initial)
        or np.any(retry+first>votes) or np.any(extra>retry) or np.any(first+extra>c.K)
        or np.any((first+extra<=c.low)!=(t[:,0]==1)) or np.any((first==0)!=(t[:,1]==1))
        or (g.service.retry==1 and np.any(retry+first!=votes))
        or (g.service.retry==0 and np.any(retry))):
        raise ArithmeticError("inconsistent first transition")
    for j,date in enumerate(c.times):
        i,h = np.where(t==date)
        if not np.array_equal(x[i,j],s[i,h]):
            raise ArithmeticError("scheduled snapshot at event time")
    if g.modes:
        for j in range(2,len(EVENTS)):
            if np.any((t[:,j]>0)&(t[:,1]>0)&(t[:,j]>=t[:,1])):
                raise ArithmeticError("event cannot follow extinction")
        for a,level in enumerate(c.crossing,2):
            for b,other in enumerate(c.crossing,2):
                if level<=other and np.any((t[:,b]>0)&((t[:,a]<0)|(t[:,a]>t[:,b]))):
                    raise ArithmeticError("threshold order")
        for j in range(2,len(EVENTS)):
            ok = t[:,j]>0
            z = v[ok,j]
            if np.any(z<=0):
                raise ArithmeticError("event after extinction")
            q = s[ok,j]/z[:,:,None]
            e,G,a = stats(g.name,q[:,0],q[:,1])
            if j==5:
                if (np.any(z<c.hurdle) or np.any(e<c.level-1.e-12) or np.any(G<c.level-1.e-12)):
                    raise ArithmeticError("deterministic threshold")
            elif np.any(a<c.crossing[j-2]-1.e-12):
                raise ArithmeticError("amplitude")
    return x,t,s


def average(x):
    return x.mean() if len(x) else None


def dist(g,pairs):
    n = pairs.sum(-1)
    ok = (n>0).all(1)
    z = pairs[ok]/n[ok,:,None]
    e,G,s = stats(g.name,z[:,0],z[:,1])
    return dict(observed=len(z),exposure=average(e),potential=average(G),
                amplitude=average(s) if g.modes else None)


def inputs(c):
    return dict(graph=c.model.name,K=c.K,n=c.n)


def incidence(cfg,c,x,t,targets):
    g = c.model
    low,end = t[:,0],t[:,1]
    for i,(u,date) in enumerate(zip(cfg["units"],c.times)):
        counts = x[:,i,0].sum(1)
        live = counts>0
        ok = (low<0)|(low>date)
        L,U = wilson(ok.sum(),len(ok))
        y = targets[u] if not g.modes else None
        yield dict(**inputs(c),units=u,date=date,clear=ok.sum(),rate=ok.mean(),mcse=se(ok),
                   lo=L,hi=U,target=y,error=ok.mean()-y if y is not None else None,
                   above=(counts>c.low).sum(),alive=live.sum(),density=counts.mean()/c.K,
                   density_mcse=se(counts/c.K),labels=(x[:,i,0]>0).sum(1).mean(),
                   **dist(g,x[:,i]))


def times(c,t,targets):
    for j,outcome in enumerate(EVENTS[:2]):
        z = t[:,j]/c.units
        if np.any(z<=0):
            raise ArithmeticError("only uncensored arms have moments")
        r = moments(z,(.1,.5))
        yield dict(**inputs(c),outcome=outcome,**r,**{
            k+"_gap":r[k]-v for k,v in targets.items()},
            raw=t[:,j].mean(),raw_se=se(t[:,j]),leading=targets["mean"]*c.units,
            step_gap=t[:,j].mean()-targets["mean"]*c.units)


def events(c,t,s):
    low,end = t[:,0],t[:,1]
    for j,name in enumerate(EVENTS):
        if j>=2 and not c.model.modes:
            continue
        u = t[:,j]
        hit = u>=0
        v = u[hit]
        q = sorted(v)
        median = q[(len(hit)-1)//2] if len(v)*2>=len(hit) else None
        yield dict(**inputs(c),event=name,count=len(v),unhit=len(hit)-len(v),
                   low_first=((low>=0)&((~hit)|(low<u))).sum(),
                   same_low=(hit&(low==u)).sum(),later_low=(hit&(low>u)).sum(),
                   later_death=(hit&(end>u)).sum(),median=median,
                   mean_hit=average(v),mcse_hit=se(v) if len(v)>1 else None,
                   density_hit=average(s[hit,j,0].sum(1)/c.K),
                   previous_hit=average(s[hit,j,1].sum(1)/c.K),
                   **dist(c.model,s[hit,j]))


def differences(cfg,census):
    index = {(v["graph"],v["K"],v["units"]):v for v in census}
    for g in ("squares","prism"):
        other = "triples" if g=="squares" else "bipartite"
        for k in cfg["K"]:
            for t in cfg["units"]:
                l,r = index[g,k,t],index[other,k,t]
                a,b = l["rate"],r["rate"]
                yield dict(left=g,right=other,K=k,units=t,primary=int(t==8),horizon=l["date"],
                           lhs=a,rhs=b,gap=a-b,mcse=np.hypot(l["mcse"],r["mcse"]),
                           lo=a-b-np.hypot(a-l["lo"],r["hi"]-b),
                           hi=a-b+np.hypot(l["hi"]-a,b-r["lo"]),
                           density_gap=l["density"]-r["density"],
                           density_se=np.hypot(l["density_mcse"],r["density_mcse"]))


def quantile_check(cfg,dates):
    with (OUT/"quantiles.csv").open() as f:
        for p in csv.DictReader(f):
            x = dates[p["graph"],int(p["K"]),p["measure"]]
            got = (x>=1)&(x<=int(p["t"]))
            low,high = wilson(got.sum(),len(got))
            yield dict(**p,n=len(got),hit=got.sum(),rate=got.mean(),mcse=se(got),lo=low,hi=high,
                       error=got.mean()-float(p["chance"]))


def slopes(cfg,cells,dates):
    ks = sorted(cfg["K"])[-3:]
    x = np.log(ks)
    w = x-x.mean()
    w /= w@w
    for g in ("squares","prism"):
        r = next(c.model.r for c in cells if c.model.name==g)
        for key in MARKS:
            t = np.stack([dates[g,K,key] for K in ks])
            complete = (t>0).all()
            target = (.375 if key=="moving" else .5)/log(r)
            slope = (w@t.mean(1)) if complete else None
            yield dict(graph=g,mark=key,min_K=ks[0],unhit=(t<0).sum(),target=target,slope=slope,
                       gap=slope-target if complete else None,
                       mcse=np.linalg.norm([se(z) for z in t]*w) if complete else None)


def targets():
    with (OUT/"survival.csv").open() as f:
        survival = {int(a["t"]):float(a["center"]) for a in csv.DictReader(f) if a["mesh"]=="360"}
    with (SINGLE/"scalar.csv").open() as f:
        v = next(a for a in csv.DictReader(f) if a["start"]=="center" and a["method"]=="ode"
                 and float(a["lam"])==0.)
    return survival,dict(mean=float(v["mean"]),var=float(v["variance"]),
                         lap1=float(v["lap1"]),lap2=float(v["lap2"]))


def main():
    cfg,cells = design()
    survival,reference = targets()
    census,passages,history,dates = [],[],[],{}
    with np.load(OUT/"paths.npz",allow_pickle=False) as p:
        if (tuple(p["events"])!=EVENTS or tuple(p["first_fields"])!=FIRST or
            list(p["units"])!=cfg["units"]):
            raise ValueError("unexpected observation fields")
        for c in cells:
            x,t,s = load(c,p)
            census.extend(incidence(cfg,c,x,t,survival))
            history.extend(events(c,t,s))
            if c.model.modes:
                for j,key in enumerate(EVENTS):
                    dates[c.model.name,c.K,key] = t[:,j]
            else:
                passages.extend(times(c,t,reference))
    table(OUT/"census.csv",census)
    table(OUT/"events.csv",history)
    table(OUT/"comparisons.csv",differences(cfg,census))
    table(OUT/"passages.csv",passages)
    table(OUT/"onset.csv",quantile_check(cfg,dates))
    table(OUT/"slopes.csv",slopes(cfg,cells,dates))


if __name__=="__main__":
    main()
