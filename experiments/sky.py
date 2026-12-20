"""C4a. Catalogue conditional tests and paired sensitivity experiments in pc."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from genesis.connectivity import connectivity,grouped
from . import cns5
from .common import stats,table

OUT = Path("results/sky")
GRID = np.arange(10,81)/20.
FIXED = ("all","accurate","inner","primary","grouped","epoch2016")
THIN = {"half":.5,"fifth":.2,"twentieth":.05}
SAMPLES = (*FIXED,"parallax",*THIN)
METRICS = ("nearest","very_close","r50","r90","scaled50","reach2","reach2_5")
BASE = 13700000


def samples(rows):
    raw = rows[rows[:,6]>=40]
    points = cns5.coordinates(raw)
    corrected = cns5.coordinates(rows,epoch=2016.)
    return {
        "all": points,
        "accurate": points[raw[:,7] <= .01*raw[:,6]],
        "inner": points[raw[:,6]>=1000/15],
        "primary": points[np.isnan(raw[:,1]) | (raw[:,2]==1)],
        "grouped": grouped(points,.1),
        "epoch2016": corrected[np.linalg.norm(corrected,axis=1)<=25],
    }


def transform(name,catalogue,arrays,trial):
    label = SAMPLES.index(name)
    base = BASE+10000*label+3*trial
    rng = np.random.default_rng(base)
    if name=="parallax":
        plx = catalogue[:,6]+rng.normal(size=len(catalogue))*catalogue[:,7]
        p = cns5.coordinates(catalogue[plx>=40],plx=plx[plx>=40])
    elif name in THIN:
        original = arrays["all"]
        p = original[rng.choice(len(original),round(THIN[name]*len(original)),replace=False)]
    else:
        p = arrays[name]
    if not trial or name not in FIXED:
        yield "observed",base,p
    if trial:
        rng = np.random.default_rng(base+1)
        direction = rng.normal(size=p.shape)
        q = direction/np.linalg.norm(direction,axis=1)[:,None]
        yield "angular",base+1,q*np.linalg.norm(p,axis=1)[:,None]
        if name in FIXED:
            rng = np.random.default_rng(base+2)
            direction = rng.normal(size=p.shape)
            q = direction/np.linalg.norm(direction,axis=1)[:,None]
            r = 15. if name=="inner" else 25.
            yield "volume",base+2,q*(r*np.cbrt(rng.random(len(p))))[:,None]


def measure(name,model,seed,trial,p):
    c = connectivity(p,GRID)
    scale = (c.n/((4*np.pi/3)*(15. if name=="inner" else 25.)**3))**(1/3)
    d = dict(sample=name,model=model,trial=trial,seed=seed,n=c.n,
             nearest=np.median(c.nearest),very_close=(c.nearest<=.1).mean(),
             r50=c.r50,r90=c.r90,scaled50=c.r50*scale,
             reach2=c.accessible[30],reach2_5=c.accessible[40])
    return d,c.largest,c.accessible


def prepare(filename):
    global _catalogue, _arrays
    _catalogue = cns5.verify(filename.read_bytes())
    _arrays = samples(_catalogue)


def batch(job):
    name,start,stop = job
    return [measure(name,model,seed,trial,p)
            for trial in range(start,stop)
            for model,seed,p in transform(name,_catalogue,_arrays,trial)]


def summarise(obs,reference):
    a,b = np.asarray(obs),np.asarray(reference)
    delta = a-b
    sa = stats(a) if len(a)>1 else {"mean":a[0],"mcse":"","q025":"","median":a[0],"q975":""}
    return {**{f"catalogue_{k}":v for k,v in sa.items()},
            **{f"control_{k}":v for k,v in stats(b).items()},
            **{f"difference_{k}":v for k,v in stats(delta).items()}}


def summaries(draws):
    rows,curves = [],[]
    for name in SAMPLES:
        data = [x for x in draws if x[0]["sample"]==name]
        actual = [x for x in data if x[0]["model"]=="observed"]
        for model in ("angular","volume") if name in FIXED else ("angular",):
            control = [x for x in data if x[0]["model"]==model]
            if name not in FIXED:
                assert [r[0]["trial"] for r in actual]==[r[0]["trial"] for r in control]
            base = dict(sample=name,control=model,draws=len(control))
            for key in METRICS:
                a = np.array([r[0][key] for r in actual])
                b = np.array([r[0][key] for r in control])
                rank = ""
                if name in FIXED and key in ("nearest","r50"):
                    beyond = np.sum(b<=a[0]) if key=="nearest" else np.sum(b>=a[0])
                    rank = (1+beyond)/(1+len(b))
                rows.append(dict(**base,metric=key,rank_tail=rank,**summarise(a,b)))
            for col,key in ((1,"largest"),(2,"accessible")):
                a,b = np.stack([r[col] for r in actual]),np.stack([r[col] for r in control])
                for i,radius in enumerate(GRID):
                    curves.append(dict(**base,metric=key,radius=radius,**summarise(a[:,i],b[:,i])))
    table(OUT/"summary.csv",rows)
    table(OUT/"curves.csv",curves)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--path", type=Path, default=cns5.DEFAULT)
    parser.add_argument("--workers",type=int, default=1)
    opt = parser.parse_args()
    catalogue = cns5.verify(opt.path.read_bytes())
    for name,p in samples(catalogue).items():
        info = measure(name,"observed",None,0,p)[0]
        print(info,flush=True)
    jobs = []
    for name in SAMPLES:
        stop = 1000 if name=="all" else 512 if name in THIN else 256
        for start in range(int(name not in FIXED),stop,8):
            jobs.append((name,start,min(start+8,stop)))
    draws = []
    with ProcessPoolExecutor(max_workers=opt.workers,initializer=prepare,initargs=(opt.path,)) as pool:
        for j,data in enumerate(pool.map(batch,jobs)):
            draws.extend(data)
            if j%50==0:
                print(jobs[j][0],j,len(jobs),len(draws),flush=True)
    table(OUT/"draws.csv",(r[0] for r in draws))
    summaries(draws)


if __name__=="__main__":
    main()
