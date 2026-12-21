"""I1b. Conditional information on visits, from six finite simulated populations."""
from __future__ import annotations

import csv
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path
from math import ceil,log,log1p

import numpy as np

from genesis.calendars import spans,select,spells,metrics
from genesis.intervals import forward,coverage,rival
from genesis.triples import variances
from .common import table

OUT = Path("results/intervals")
SOURCE = Path("results/terminal")
MODES = {"base":(.2,4.),"rare":(.04,4.),"bright":(.7,4.),"thin":(.2,.4),"dense":(.2,40.)}
RULES = ("any","recovery","fixed","middle")
GRID = np.array(list(combinations(range(25),3)))
DEMO = np.array([[.25,.1,.5],[0,.14,.18],[0,0,.04]])
TARGET = .1


@dataclass(frozen=True)
class Population:
    id: str
    t: int
    starts: np.ndarray
    delays: np.ndarray
    end: np.ndarray
    survival: np.ndarray

    @property
    def dates(self):
        return np.rint((8+np.arange(25))*self.t/8.).astype(np.int64)

    @property
    def arrivals(self):
        a = np.zeros(len(self.starts))
        for j in self.delays:
            a[j:] += self.starts[:len(a)-j]/len(self.delays)
        return a

    @property
    def coverage(self):
        return spans(self.dates,self.arrivals,self.survival)


def populations():
    with (SOURCE/"fresh_forecast.csv").open() as f:
        refs = list(csv.DictReader(f))
    with np.load(SOURCE/"fresh_paths.npz") as p,np.load(SOURCE/"fresh_counts.npz") as c:
        index = p["events"].tolist().index("extinct")
        for r in refs:
            key,t = r["id"],int(r["t"])
            h = 4*t
            n = c[key][0]
            if len(c[key])!=h+1 or n!=4096:
                raise ValueError("unexpected archive")
            end = p[key+"_dates"][:,index]
            end = np.where(end<0,h+1,end)
            if not np.array_equal(n-np.bincount(end,minlength=h+2).cumsum()[:h+1],c[key]):
                raise ValueError("count and path sources disagree")
            u = np.arange(h+1)
            a = np.where((u>=t)&(2*u<3*t),3.,1.)
            yield Population(key,t,a/a.sum(),np.array([0,round(t/2),round(3*t/4)]),
                             end,c[key]/n)


def distance(a,b):
    # By weight of the *observed* word, not the hidden occupancy count.
    k = np.array([i.bit_count() for i in range(len(a))])
    terms = np.bincount(k,weights=(np.sqrt(a)-np.sqrt(b))**2)
    d = float(terms.sum())
    return dict(d2=d,cells=ceil(log(TARGET)/log1p(-d/2.)),empty=terms[0],
                one=terms[1],two=terms[2],three=terms[3] if len(terms)>3 else 0.)


def floating():
    c = coverage(DEMO)
    x,y,z = np.diag(c)
    a = x*y*z+c[0,1]*z+c[0,2]*y+c[1,2]*x+c[0,2]
    c3 = (np.sqrt(a+c[0,2])-np.sqrt(a))**2
    c2 = (np.sqrt(x*x+x)-np.sqrt(x*x+2*x))**2
    for k in range(1,21):
        q = 2.**(-k)
        t = forward(DEMO,q)
        d = distance(t,forward(*rival(DEMO,q,2.)))
        yield dict(case="triple",q=q,scale=1.,asymptotic=c3*q**3,ratio=d["d2"]/(c3*q**3),**d)
        w = np.array([[0.,x],[0.,0.]])
        d = distance(forward(w,q),forward(w*.5,2.*q))
        yield dict(case="paired",q=q,scale=1.,asymptotic=c2*q**2,ratio=d["d2"]/(c2*q**2),**d)
    q = .25
    for k in range(-12,8):
        l = 2.**k
        t = forward(DEMO*l,q)
        d = distance(t,forward(*rival(DEMO*l,q,2.)))
        yield dict(case="activity",q=q,scale=l,asymptotic=t[0],ratio=d["d2"]/t[0],**d)
        if t[0]<1.e-40:
            break


def choices(summary):
    mid = np.flatnonzero((GRID[:,0]==0)&(GRID[:,2]==24))
    fixed = mid[GRID[mid,1]==12].item()
    return dict(any=np.argmax(summary["chance"]),recovery=np.argmin(summary["qvar"]),
                fixed=fixed,middle=mid[np.argmin(summary["svar"][mid])])


def evaluate(pop,mode):
    q,l = MODES[mode]
    matrix = select(pop.coverage,GRID)*l
    out = metrics(matrix,q)
    a = choices(out)
    rows = []
    for r,i in a.items():
        w = spells(matrix[i])
        t = forward(w,q)
        # Check the winners with the independent OR probability engine and
        # per-word gradient, rather than the log-void covariance calculation.
        v = variances(t)
        np.testing.assert_allclose(v,[out[k][i] for k in ("qvar","svar")],rtol=2.e-7)
        np.testing.assert_allclose(1-t[0],out["chance"][i],rtol=2.e-11)
        rows.append(dict(id=pop.id,mode=mode,q=q,intensity=l,rule=r,index=i,
                        start=pop.dates[GRID[i,0]],mid=pop.dates[GRID[i,1]],last=pop.dates[GRID[i,2]],
                        **{k:v[i] for k,v in out.items()},triple=t[7],
                        any_cost=out["chance"][i]/out["chance"][a["any"]],
                        recovery_cost=out["qvar"][i]/out["qvar"][a["recovery"]],
                        **{f"w{j}{k}":w[j,k] for j in range(3) for k in range(j,3)}))
    return rows,out,a


def transfer(pairs):
    for source,(_,_,sel) in pairs.items():
        for target,(_,metrics,best) in pairs.items():
            for rule in RULES[:2]:
                key = {"any":"chance","recovery":"qvar"}[rule]
                i,j = sel[rule],best[rule]
                yield dict(source=source,target=target,rule=rule,index=i,best=j,
                           value=metrics[key][i],optimum=metrics[key][j],
                           ratio=metrics[key][i]/metrics[key][j])


def main():
    from .intervals_info import main as check
    table(OUT/"floating.csv",floating())
    check()
    archive = dict(grid=GRID)
    rows,others = [],[]
    pop = list(populations())
    for mode in MODES:
        trial = {p.id:evaluate(p,mode) for p in pop}
        for pid,(r,m,_) in trial.items():
            rows.extend(r)
            for k,value in m.items():
                archive[f"{pid}_{mode}_{k}"] = value
        others.extend(dict(mode=mode,**r) for r in transfer(trial))
    table(OUT/"calendars.csv",rows)
    table(OUT/"transfer.csv",others)
    np.savez_compressed(OUT/"grid.npz",**archive)


if __name__=="__main__":
    main()
