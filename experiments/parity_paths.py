"""C3d. Fresh uncapped two-site samples without using parity or reflection."""
from __future__ import annotations


import numpy as np

from .common import table


def sample(n,seed,rate,delay,window,life):
    rng = np.random.default_rng(seed)
    count = np.zeros(n,dtype=int)
    lag = np.full(n,life)
    idx = np.arange(n)
    while idx.size:
        attempts_from = np.maximum(delay,life-lag[idx])
        lag[idx] = attempts_from + rng.exponential(1/rate,len(idx))
        idx = idx[lag[idx]<delay+window]
        count[idx] += 1
    return count


def main():
    rows = []
    hist = []
    settings = [(x,y) for x in (0.,.25,1.,3.) for y in (.4,1.8,4.4,8.,16.)]+[(0.,40.)]
    for i,(ratio,z) in enumerate(settings):
        b = 4.
        a = b*ratio
        seed = 10500100+i
        values = sample(500000,seed,z/b,2.,a+b,4+2*a+b)
        parity = (values%2)==0
        base = dict(i=i,alpha=ratio,z=z,seed=seed,n=len(values))
        for name,arr in [("even",parity),("positive_even",parity&(values>0)),
                         ("mean",values),("pgf_negative",(-.5)**values),
                         ("pgf_positive",.75**values)]:
            rows.append(dict(**base,metric=name,observed=arr.mean(),
                             se=arr.std(ddof=1)/np.sqrt(len(values))))
        bins = np.bincount(values)
        for j in np.flatnonzero(bins):
            hist.append(dict(i=i,depth=j,count=bins[j]))
        print(i,ratio,z,int(parity.sum()),int(np.sum(values>0)),int(values.max()),flush=True)
    table("results/return/replicates.csv",rows)
    table("results/return/histogram.csv",hist)


if __name__=="__main__":
    main()
