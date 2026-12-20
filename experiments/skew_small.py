"""D2h. All masks with informed and uninformed orientation of the sampling imbalance."""
from __future__ import annotations

from itertools import product

import numpy as np

from genesis.epochs import finite
from .ages import all_times
from .common import table
from .epoch_paths import OUT
from .skew import observed,sampler

SAMPLES = 4096


def parallel(y,a,s):
    m = y.shape[1]
    mask = all_times(m)
    k = mask.sum(axis=1)
    q = k*(1-k/m)+s/2
    center = y.mean(axis=1,keepdims=True)
    r = (y-center) @ mask.T
    fixed = -.5*np.log(q)+r*r/(2*s*q)
    supplied = k*np.log1p(a)+(m-k)*np.log1p(-a)
    unknown = np.logaddexp(supplied,supplied[::-1])
    d = r*(k/m/q)
    conditional = s/m+s*(k/m)**2/q
    results = []
    for logp in (supplied,unknown,supplied[::-1]):
        x = fixed+logp
        w = np.exp(x-np.max(x,axis=1,keepdims=True))
        w /= w.sum(axis=1,keepdims=True)
        shift = (w*d).sum(axis=1)
        v = (w*(conditional+(d-shift[:,None])**2)).sum(axis=1)
        results.extend((center[:,0]-shift,v))
    return np.stack(results)


def calculate():
    for i,(m,s,a) in enumerate(product((4,8,12),(.125,1.),(0.,.4,-.4,.8,-.8))):
        seed = 60570000+i
        rng = np.random.default_rng(seed)
        items = []
        check = 0.
        for j in range(SAMPLES//128):
            base = sampler(rng,128,m)
            y,target,_,_ = observed(base,a,s)
            known,r,unknown,v,reversed_,_ = parallel(y,a,s)
            if j==0:
                z,w = finite(y[0],np.full(m,a),s)
                check = max(abs(z-known[0]),abs(w-r[0]))
                if check>1.e-10:
                    raise ArithmeticError("mask sums disagree")
            if not a:
                if np.max(abs(known-unknown))>1.e-12:
                    raise ArithmeticError("symmetric protocols should coincide")
            items.append(np.stack((r,(known-target)**2,(unknown-target)**2,v,(reversed_-target)**2)))
        x = np.concatenate(items,axis=1)
        row = dict(m=m,noise=s,imbalance=a,n=SAMPLES,seed=seed,discrepancy=check)
        for name,v in zip(("known","realized","unsigned","mixed_conditional","wrong"),x,strict=True):
            row[name] = v.mean()
            row[name+"_se"] = v.std(ddof=1)/np.sqrt(SAMPLES)
        # The mixed posterior variance has a risk interpretation averaged over both signs.
        row["linear"] = (1+a)**2/2+(.5*(1-a*a)+s)/m
        yield row


if __name__=="__main__":
    table(OUT/"skew_small.csv",calculate())
