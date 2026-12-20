"""Check independent-offer acceleration at small, dense, and rare workloads."""
from math import sqrt

from mpmath import mp
import numpy as np

from genesis.randomness import stream
from genesis.offer_time import boundary
from .common import table
from .offer_forecast import PATH
from .convention_counts import covered, critical_lifetime, continuation


def distribution(balls, places):
    """Occupancy Markov chain, one independent proposal at a time."""
    if places<1 or balls<0 or places*balls>5.e6:
        raise ValueError("small examples only")
    p = np.zeros(places+1)
    p[0] = 1.
    stay = np.arange(places+1)/places
    for _ in range(balls):
        after = p*stay
        after[1:] += (p*(1-stay))[:-1]
        p = after
    return p


def analytic(balls, places):
    with mp.workdps(58):
        d = mp.mpf(places)
        empty = (1-1/d)**balls
        both = (1-2/d)**balls
        var = d*empty*(1-empty)+d*(d-1)*(both-empty**2)
        return float(d*(1-empty)),float(var)


def assess():
    examples = [(4,5),(70,20),(72,65),(200,140),(123,1002),(180,4500),
                (400,7000),(190,250),(4107,4096),(4000,67108864),(40000,67108864),
                (7*10**6,1<<26),(1<<27,1<<27)]
    n = 120000
    for balls,d in examples:
        rng = stream(892533, "collision-count",str(balls),str(d))
        m,v = analytic(balls,d)
        x = covered(rng,balls,d,n)
        y = (x-m)**2
        z = (x.mean()-m)/sqrt(v/n)
        err = (y.mean()-v)/sqrt(y.var(ddof=1)/n)
        distance = ""
        if balls*d<=5.e6:
            exact = distribution(balls,d)
            observed = np.bincount(x,minlength=d+1)/n
            distance = abs(exact-observed).sum()/2
        yield dict(offers=balls,free=d,trials=n,mean=m,observed=x.mean(),z=z,variance=v,
                   mse=y.mean(),z_variance=err,distance=distance)


def compare():
    for K,initial,steps in [(96,96,12),(512,512,10),(4096,32,15),(65536,128,10)]:
        r = boundary(.01)
        size = 8192
        counts = np.zeros((size,2,2,3),dtype=np.int64)
        counts[:,0,0,2]=initial
        times = [1,2,steps]
        ref = continuation(stream(8185,str(K)), r, K, counts, times, placement="collision")
        ends,fast = critical_lifetime(stream(5020,str(K)),r,K,counts,times)
        if not np.array_equal((ends[:,None]>times),fast.sum(axis=(2,3,4))>0):
            raise ArithmeticError("extinction schedule")
        def stats(data,j):
            z=data[:,j]
            m=z.sum(axis=(1,2,3))
            valid=m-z[:,:,:,2].sum(axis=(1,2))
            return dict(active=m,filled=m==K,zero=m==0,valid=valid,common=z[:,0,0,0],
                        writers=z[:,0].sum(axis=(1,2)))
        for j,t in enumerate(times):
            u,v=stats(ref,j),stats(fast,j)
            for key,s in u.items():
                f=v[key]
                err=sqrt((s.var(ddof=1)+f.var(ddof=1))/size)
                yield dict(capacity=K,initial=initial,steps=t,each=size,metric=key,
                           reference=s.mean(),accelerated=f.mean(),se_delta=err,
                           z=(s.mean()-f.mean())/err if err else "")


if __name__=="__main__":
    table(PATH/"coverage.csv",assess())
    table(PATH/"accelerator.csv",compare())
