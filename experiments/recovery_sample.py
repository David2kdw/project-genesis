"""New G3 finite draws. Keep compact per-trajectory measurements."""
from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor,as_completed
from time import monotonic

import numpy as np

from genesis.randomness import stream
from .assembly import columns,as_dict,simulate
from .recovery import design,OBS,OUT


FIELDS = ("time","active","complete","aligned","origins","one_offset","later_origins",
          "later_count","later_matched_origins","later_matched_count","later_largest",
          "later_oldest","later_age4","later_age32","later_age64","early_offset",
          "cross","compatible","positive","negative","all_square","all_fourth")


def trial(job):
    seed,c,offset,n = job
    rng = stream(seed,"G3 observations",c.name,str(offset))
    x = simulate(rng,c.rule,c.H**2,n,c.cap,thresholds=c.targets,times=[c.date],
                 wait_for_times=True,freeze=c.stop,extra=True)
    d = as_dict(x)
    return np.stack([d[k] for k in FIELDS],axis=0)


def validate(c,z):
    q = dict(zip(FIELDS,z,strict=True))
    t,x = q["time"],q["complete"]
    late = q["later_origins"]
    if (z.shape!=(len(FIELDS),c.n,len(OBS)) or not np.isfinite(z).all() or
        np.any(z[1:]<0.) or np.any(x>q["active"]) or np.any(q["active"]>c.H**2) or
        np.any(t[:,-1]<0) or np.any(t>c.cap) or np.any(t>t[:,-1:]) or
        np.any(t[:,4]!=np.where(t[:,-1]>=c.date,c.date,-1)) or
        np.any(q["aligned"]>x) or (c.stop and late.any()) or late[:,0].any() or
        np.any(q["later_matched_origins"]>late) or np.any(late>q["origins"]) or
        np.any(late>q["later_count"]) or np.any(q["later_count"]>x) or
        np.any(q["later_matched_count"]>q["aligned"]) or
        np.any(q["later_matched_count"]>q["later_count"]) or
        np.any(q["later_largest"]>q["later_count"]) or np.any(q["later_age4"]>q["later_age32"]) or
        np.any(q["later_age32"]>q["later_age64"]) or np.any(q["later_age64"]>late) or
        np.any(q["cross"]<q["positive"]+q["negative"]) or np.any(q["cross"]<q["compatible"])):
        raise ArithmeticError("unexpected G3 outcome")
    for i,target in enumerate(c.targets):
        ok = t[:,i]>=0
        if (np.any(x[ok,i]<target) or np.any(x[~ok,-1]>=target)
                or (i>0 and np.any((t[ok,i-1]<0)|(t[ok,i-1]>t[ok,i])))):
            raise ArithmeticError("inconsistent first hit")
    return q


def archive(c):
    return OUT/"histories"/(c.name+".npz")


def load(c):
    with np.load(archive(c),allow_pickle=False) as f:
        if tuple(f["observations"])!=OBS or tuple(f["fields"])!=FIELDS:
            raise ArithmeticError("wrong G3 measurements")
        z = np.concatenate((f["counts"],f["powers"]),axis=0).transpose(0,2,1)
    return validate(c,z)


def store(c,z):
    validate(c,z)
    values = z.transpose(0,2,1)
    actual = values[:-2]
    dtype = np.int32 if actual.max()<=np.iinfo(np.int32).max else np.int64
    np.savez_compressed(archive(c),observations=OBS,fields=FIELDS,
                        counts=actual.astype(dtype),powers=values[-2:])
    for k,x in load(c).items():
        if not np.array_equal(x,z[FIELDS.index(k)]):
            raise ArithmeticError("rounding in stored result")


def run(workers):
    cfg,cases = design()
    for name in ("passage","date"):
        if not (OUT/(name+".csv")).is_file():
            raise ValueError("missing predictions")
    (OUT/"histories").mkdir(parents=True,exist_ok=True)
    columns(True)
    n = cfg["block"]
    batch = [(cfg["seed"],c,o,min(n,c.n-o)) for c in cases for o in range(0,c.n,n)]
    batch.sort(key=lambda a:(-a[1].power,a[1].label!="main",a[1].name))
    groups = defaultdict(dict)
    start = monotonic()
    with ProcessPoolExecutor(workers) as pool:
        tasks = {pool.submit(trial,job):job for job in batch}
        for i,f in enumerate(as_completed(tasks),1):
            _,c,o,_ = tasks[f]
            groups[c][o] = f.result()
            if len(groups[c])*n>=c.n:
                block = groups.pop(c)
                data = np.concatenate([block[p] for p in sorted(block)],axis=1)
                store(c,data)
                print(i,len(tasks),c.name,round(monotonic()-start,1),flush=True)
    if groups:
        raise ArithmeticError("incomplete trials")


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=1)
    run(parser.parse_args().workers)
