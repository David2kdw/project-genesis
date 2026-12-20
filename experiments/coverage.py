"""C1. Exact interval laws vs independent direct Poisson simulation."""
from __future__ import annotations

from math import sqrt
from pathlib import Path

import numpy as np

from genesis.coverage import Pulse, cluster, exposure
from .common import table


def chain(direction, speed=.8):
    return [Pulse(8*i/speed,10,100+direction*8*i) for i in range(5)]


def families():
    inward = chain(-1)
    outward = chain(1)
    return {
        "one": [[Pulse(0,10,100)]],
        "inward": [inward], "outward": [outward],
        "sphere": [chain(0)], "slow": [chain(-1,.4)],
        "mixed": [inward,outward], "global": [inward,outward],
        "siblings": [[Pulse(50,10,84+8*i) for i in range(5)]],
    }


def direct(rng, n, rate, types, shared_type, retarded, finite, thinning):
    # Fixed wide bracket covering all contributing origins for all cases.
    lo, hi = (0,125) if finite else (-240,0)
    now = hi
    batch = 10000
    hist = []
    data = np.array([[[p.delay,p.duration,p.distance] for p in pulses]
                     for pulses in types])
    assert now - (data[:,:,0] + data[:,:,1] + data[:,:,2]).max() >= -240
    for start in range(0,n,batch):
        size = min(n-start,batch)
        k = rng.poisson(rate*(hi-lo),size)
        total = k.sum()
        idx = np.repeat(np.arange(size),k)
        age = now-rng.uniform(lo,hi,total)
        if shared_type:
            kind = rng.integers(len(types),size=size)[idx]
        else:
            kind = rng.integers(len(types),size=total)
        hits = np.zeros(total,dtype=int)
        for pulse in range(data.shape[1]):
            delay,length,distance = data[kind,pulse,:].T
            signal_age = age-delay-distance*int(retarded)
            seen = (signal_age>=0)&(signal_age<length)
            if thinning=="individual":
                seen &= rng.random(total)<.3
            hits += seen
        if thinning=="family":
            hits *= rng.random(total)<.3
        hist.append(np.bincount(idx,hits,minlength=size))
    return np.concatenate(hist)


def mixture_moments(laws):
    avg = lambda xs: sum(xs) / len(laws)
    mu = avg(x.cumulant(1) for x in laws)
    var, m4 = 0.,0.
    for x in laws:
        d = x.cumulant(1)-mu
        v = x.cumulant(2)
        var += v+d*d
        m4 += (x.cumulant(4)+3*v*v+4*d*x.cumulant(3)+6*d*d*v+d**4)
    return dict(mean=mu, void=avg(x.void for x in laws),
                variance=var/len(laws)), m4/len(laws)


def evaluate():
    n = 120000
    for index, (case,types) in enumerate(families().items()):
        rate = 2 / (10*len(types[0]))
        for retarded in (False,True):
            for finite in (False,True):
                shared_type = case=="global"
                dist = [(1/len(types),p) for p in types]
                groups = [[(1,p)] for p in types] if shared_type else [dist]
                setting = (dict(visits=[125],horizon=(0,125)) if finite else {})
                laws = [cluster(rate,g,retarded=retarded,**setting) for g in groups]
                for i, thinning in enumerate(("perfect","individual","family")):
                    conditional = [law.thin(1 if not i else .3,shared=i==2)
                                   for law in laws]
                    target,m4 = mixture_moments(conditional)
                    seed = 9216700+index*100+int(retarded)*10+int(finite)*3+i
                    values = direct(np.random.default_rng(seed),n,rate,types,shared_type,
                                    retarded,finite,thinning)
                    row = dict(case=case,retarded=int(retarded),finite=int(finite),
                               thinning=thinning,seed=seed,n=n,rate=rate)
                    mu,var,p0 = target["mean"],target["variance"],target["void"]
                    observed = (values.mean(),(values==0).mean(),values.var(ddof=1))
                    se2 = (var/n,p0*(1-p0)/n,(m4-(n-3)/(n-1)*var**2)/n)
                    for key, estimate, variance in zip(target,observed,se2):
                        row[key] = target[key]
                        row[key+"_mc"] = estimate
                        row[key+"_se"] = sqrt(max(0,variance))
                        if variance>0:
                            row[key+"_z"] = (estimate-target[key])/sqrt(variance)
                        else:
                            assert estimate == target[key]
                            row[key+"_z"] = ""
                    yield row


def repeated():
    for case,types in families().items():
        if case=="global":
            continue
        dist = [(1/len(types),p) for p in types]
        rate = 2 / (10*len(types[0]))
        p0 = cluster(rate,dist).void
        for gap in range(101):
            pair = cluster(rate,dist,visits=(0,gap))
            dwell = cluster(rate,dist,dwell=gap)
            yield dict(case=case,gap=gap,p0=p0,
                       joint_void=pair.void,log_ratio=2*sum(cluster(rate,dist).rates)-sum(pair.rates),
                       continuous=dwell.void,quiet_if_quiet=dwell.void/p0)


def main():
    out = Path("results/coverage")
    rows = list(evaluate())
    table(out/"counts.csv",rows)
    table(out/"repeated.csv",repeated())
    table(out/"spectra.csv",(
        dict(case=case,variant=j,retarded=int(retarded),multiplicity=m,width=width)
        for case,types in families().items()
        for j,pulses in enumerate(types) for retarded in (False,True)
        for m,width in enumerate(exposure(pulses,retarded=retarded),1)
    ))
    for metric in ("mean","void","variance"):
        worst = max(rows,key=lambda r:abs(r[metric+"_z"] or 0))
        print(metric,worst["case"],worst["seed"],worst[metric+"_z"])


if __name__ == "__main__":
    main()
