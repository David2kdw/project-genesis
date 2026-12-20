"""Independent finite histories of G. Forecasts must already be present."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from time import monotonic

import numpy as np

from genesis.randomness import stream
from .assembly import columns, simulate, as_dict
from .assembly_panel import design, OUT, LABELS


SPECIAL = ("common_square","common_fourth","all_square","all_fourth","compatible_mass")


def trial(job,domain="G finite assembly"):
    seed,c,o,n = job
    rng = stream(seed,domain,c.name,str(o))
    return simulate(rng,c.rule,c.K,n,c.cap,thresholds=c.thresholds,times=[c.date],
                    placement=c.placement,wait_for_times=True)


def file(c,out=OUT):
    return out/"histories"/(c.name+".npz")


def verify(c,a):
    if a.shape!=(c.n,len(LABELS),len(columns())) or not np.isfinite(a).all():
        raise ArithmeticError("incorrect shape")
    q = as_dict(a)
    n,x,t = q["active"],q["complete"],q["time"]
    final=t[:,-1]
    if (np.any(t< -1) or np.any(t>final[:,None]) or np.any(final<0) or
            np.any(n>c.K) or np.any(a[:,:,1:]<0.) or np.any(final>c.cap) or
            np.any(x+q["bare"]+q["reader"]+q["writer"]!=n) or
            np.any(q["origins"]>x) or np.any(q["largest"]>x) or
            np.any(q["origins"]!=sum(q["n_"+r] for r in ("reader","writer","simultaneous"))) or
            np.any(x!=sum(q["mass_"+r] for r in ("reader","writer","simultaneous"))) or
            np.any(q["all_square"]>x*x) or np.any(q["all_square"]<q["common_square"]) or
            np.any(q["compatible_mass"]>x*x-q["all_square"]) or
            np.any(q["cross"]<q["compatible"]) or
            np.any(q["cross"]<q["positive"]+q["negative"])):
        raise ArithmeticError(f"census consistency in {c.name}")
    for j,z in enumerate(c.thresholds):
        ok = t[:,j]>=0
        if (np.any(x[ok,j]<z) or np.any(x[~ok,-1]>=z) or
                (j>0 and np.any((t[ok,j-1]>t[ok,j])|(t[ok,j-1]<0)))):
            raise ArithmeticError("first-arrival consistency")
    if np.any(t[:,3]!=np.where(final>=c.date,c.date,-1)):
        raise ArithmeticError("calendar observation missing")
    if np.any((n[:,-1]>0)&(final<c.cap)&((t[:,2]<0)|(t[:,3]<0))):
        raise ArithmeticError("early censoring")


def save(c,a,out=OUT):
    verify(c,a)
    small = tuple(key for key in columns() if key not in SPECIAL)
    x = as_dict(a)
    m = np.stack([x[k].T for k in small])
    narrow = m.astype(np.int32)
    if not np.array_equal(narrow,m):
        raise ArithmeticError("precision loss")
    big = np.stack([x[k].T for k in SPECIAL])
    np.savez_compressed(file(c,out),rows=LABELS,integer_columns=small,real_columns=SPECIAL,
                        counts=narrow,moments=big,thresholds=c.thresholds,date=c.date,cap=c.cap)


def load(c,out=OUT):
    with np.load(file(c,out),allow_pickle=False) as f:
        if (tuple(f["rows"])!=LABELS or list(f["thresholds"])!=c.thresholds or
                f["date"].item()!=c.date or f["cap"].item()!=c.cap):
            raise ArithmeticError("wrong design")
        data = dict(zip(f["integer_columns"],f["counts"],strict=True))
        data.update(dict(zip(f["real_columns"],f["moments"],strict=True)))
    a = np.stack([data[k].T for k in columns()],axis=2)
    verify(c,a)
    return a


def run(workers):
    sample(workers,*design(),OUT,"G finite assembly")


def sample(workers,cfg,cells,out,domain):
    for name in ("predictions","calendar"):
        if not (out/(name+".csv")).is_file():
            raise ValueError("missing G forecasts")
    (out/"histories").mkdir(exist_ok=True,parents=True)
    columns()
    n = cfg["block"]
    jobs = [(cfg["seed"],c,o,min(n,c.n-o)) for c in cells for o in range(0,c.n,n)]
    jobs.sort(key=lambda z:(-z[1].power,z[1].case))
    groups = {c:{} for c in cells}
    start = monotonic()
    with ProcessPoolExecutor(workers) as pool:
        tasks = {pool.submit(trial,job,domain):job for job in jobs}
        for i,f in enumerate(as_completed(tasks),1):
            _,c,o,_ = tasks[f]
            group = groups[c]
            group[o] = f.result()
            if n*len(group)>=c.n:
                x = np.concatenate([group[k] for k in sorted(group)])
                save(c,x,out)
                if not np.array_equal(x,load(c,out)):
                    raise ArithmeticError("archive mismatch")
                groups.pop(c)
                print(i,len(jobs),c.name,round(monotonic()-start,1),flush=True)
    if groups:
        raise ArithmeticError("incomplete G batch")


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=1)
    run(parser.parse_args().workers)
