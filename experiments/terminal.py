"""H4h. Survival by age from archived prism paths and fresh out-of-sample tests."""
from __future__ import annotations

import argparse
from math import log,sqrt
from pathlib import Path

import numpy as np

from genesis.prism import scales
from genesis.terminal import Families,scalar
from genesis.traffic import rates
from .common import read,table
from .prism_plan import design,OUT as EARLY
from .terminal_clock import forecasts

OUT = Path("results/terminal")
NAMES = ("families","individuals","balanced","plateau")


def jobs(mode):
    if mode=="existing":
        cfg,cells,rows = design()
        return cells,rows,EARLY/"paths.npz"
    from .terminal_trial import design as testing
    return testing()


def compute(mode):
    cells,rows,_ = jobs(mode)
    cfg = read("configs/terminal.json")
    values = dict(models=NAMES)
    profiles = []
    for i,(key,c) in enumerate(cells.items()):
        q = rows[key]
        a = scales(float(q["setting"]))
        gap = a.z.B-rates(c.model.rule)[1]/2.
        law = Families.of(a)
        coeff,terms = law.constant()
        H,shift = law.timing(a)
        t,stop = int(q["base_time"]),c.times[-1]
        main = forecasts(a,c.K,gap,stop,cfg["bins"])
        v0 = scalar(a,c.K,gap,0,stop)
        y = np.column_stack((main,v0,np.full(stop+1,float(q["prediction"]))))
        values[key] = y
        profiles.append(dict(id=key,setting=q["setting"],K=c.K,profile=q["profile"],
                             t=t,stop=stop,mean=law.mean,pair=law.pair,constant=coeff,
                             terms=terms,first_order=H*log(c.K),second=shift*log(log(c.K)),
                             grid=cfg["bins"],rise=max(0.,np.max(np.diff(main[:,0]))),
                             **{f"at_t_{k}":z for k,z in zip(NAMES,y[t])},
                             **{f"final_{k}":z for k,z in zip(NAMES,y[-1])}))
        if (i+1)%6==0:
            print(i+1,len(cells),key,flush=True)
    table(OUT/(mode+"_forecast.csv"),profiles)
    np.savez_compressed(OUT/(mode+"_curves.npz"),**values)


def empirical(loss,stop):
    if (loss.ndim!=1 or loss.dtype.kind not in "iu" or (loss< -1).any()
        or (loss==0).any() or (loss>stop).any() or len(loss)<2):
        raise ValueError("bad dates")
    return 1.-np.cumsum(np.bincount(loss[loss>0],minlength=stop+1))/len(loss)


def interval(n,alpha=.05):
    return sqrt(log(2./alpha)/(2*n))


def measures(d,t):
    y = np.abs(d)
    peak = y.argmax()
    return dict(at_t=d[t],late=d[-1],peak=int(peak),signed_peak=d[peak],sup=y[peak],
                mean_abs=y[1:].mean(),rmse=np.sqrt(np.mean(d[1:]**2)),
                before_2t=y[1:2*t+1].mean())


def score(mode):
    cells,rows,path = jobs(mode)
    details,side,selection = [],[],[]
    cur = {}
    with np.load(OUT/(mode+"_curves.npz"),allow_pickle=False) as pred, \
         np.load(path,allow_pickle=False) as paths:
        if tuple(pred["models"])!=NAMES or paths["events"][1]!="extinct":
            raise ValueError("column order")
        for key,c in cells.items():
            q = rows[key]
            t,stop,n = int(q["base_time"]),c.times[-1],c.n
            death = paths[key+"_dates"][:,1]
            obs = empirical(death,stop)
            f = pred[key]
            states = paths[key+"_layers"][:,:,0].sum(-1)>0
            if (len(death)!=n or f.shape!=(stop+1,4) or not np.all(np.isfinite(f)) or
                not np.array_equal(states,(death[:,None]<0)|(death[:,None]>np.array(c.times)))):
                raise ValueError("history check")
            cur[key] = np.round(n*obs).astype(np.int32)
            inputs = dict(id=key,K=c.K,setting=q["setting"],profile=q["profile"],n=n,t=t,last=stop)
            for name,z in zip(NAMES,f.T):
                d = measures(obs-z,t)
                details.append(dict(**inputs,model=name,**d,
                                    over_single=int(d["sup"]>interval(n)),
                                    over_all=int(d["sup"]>interval(n,.05/len(cells)))))
            for v in (1./4,1./2,3./4,1.,1.25,1.5,1.75,2.,3.,4.):
                i = round(v*t)
                if i<=stop:
                    side.append(dict(**inputs,multiple=v,date=i,alive=cur[key][i],observed=obs[i],
                                     **dict(zip(NAMES,f[i]))))
            selection.append(dict(**inputs,after_t=cur[key][t],after_2t=cur[key][2*t],
                                  after_end=cur[key][-1],extra=cur[key][t]-cur[key][2*t],
                                  estimated=n*(f[t,0]-f[2*t,0]),unadjusted=n*(f[t,1]-f[2*t,1]),
                                  margin=interval(n),simultaneous=interval(n,.05/len(cells))))
    table(OUT/(mode+"_metrics.csv"),details)
    table(OUT/(mode+"_ages.csv"),side)
    table(OUT/(mode+"_extra.csv"),selection)
    table(OUT/(mode+"_summary.csv"),summaries(details))
    np.savez_compressed(OUT/(mode+"_counts.npz"),**cur)


def summaries(rows):
    for name in NAMES:
        all_cells = [r for r in rows if r["model"]==name]
        for cap in [0,*sorted({r["K"] for r in all_cells})]:
            selected = [r for r in all_cells if not cap or cap==r["K"]]
            yield dict(model=name,K=cap or "all",cells=len(selected),
                       average_sup=np.mean([r["sup"] for r in selected]),
                       largest_sup=max(r["sup"] for r in selected),
                       outside=sum(r["over_single"] for r in selected),
                       simultaneous=sum(r["over_all"] for r in selected),
                       at_t_mae=np.mean([abs(r["at_t"]) for r in selected]),
                       late_mae=np.mean([abs(r["late"]) for r in selected]),
                       average_mae=np.mean([r["mean_abs"] for r in selected]),
                       before_2t_mae=np.mean([r["before_2t"] for r in selected]))


if __name__=="__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("mode",choices=["existing","fresh"])
    ap.add_argument("action",choices=["plan","score"])
    args = ap.parse_args()
    (compute if args.action=="plan" else score)(args.mode)
