"""Third implementation restricted to the G-audit case. No native census calls."""
import numpy as np

from genesis.randomness import stream
from .common import table

K = 48
N = 131072
BATCH = 1024
METRICS = ["cross","compatible","complete","origins"]


def block(rng, n=BATCH):
    # Unlabelled binary signs are drawn the first time each circuit is fitted.
    row = np.arange(n)[:,None]
    index = np.broadcast_to(np.arange(K,dtype=np.int32),(n,K))
    w = np.full(index.shape,-1,dtype=np.int32)
    r = w.copy()
    old = w.copy()
    occupied = np.ones_like(w,dtype=bool)
    origin = np.zeros_like(w)
    blank = np.zeros(n,dtype=np.int64)
    compatible,cross = blank.copy(),blank.copy()
    metrics = []

    def choose(p):
        return rng.random(index.shape)<p
    def inherit(stored,src,rate,live):
        sign = stored[row,src]
        present = choose(np.where(sign>=0,1.-.08/np.sqrt(K),rate/np.sqrt(K)))
        fresh = rng.integers(2,size=index.shape,dtype=np.int32)
        return np.where(live&present,np.where(sign<0,fresh,sign),-1)
    for time in range(1,17):
        # No absolute symbol simulation. Fresh increments are conditionally
        # independent, high on a matching mark with probability .95.
        high = choose(np.where(old<0,.5,np.where(r==old,.95,.05)))
        activate = occupied & (r>=0) & choose(.8)
        attempts = occupied.astype(int)+activate*(high.astype(int)-choose(.65))
        good = ((attempts>=1)&choose(.95)).astype(int)+((attempts==2)&choose(.95))
        claim = choose(.35)&(good>0)
        supply = good-claim
        # Randomize a padded ticket list, pack the valid entries to the left,
        # and deal them in a separate random permutation of all old sites.
        ticket = np.concatenate([np.where(supply>=j,index,-1) for j in (1,2)],axis=1)
        ticket = rng.permuted(ticket,axis=1)
        valid = ticket>=0
        order = np.cumsum(valid,axis=1,dtype=np.int32)-1
        order[~valid] = 2*K
        packed = np.full((n,2*K+1),-1,dtype=np.int32)
        # All repeated writes at sentinel 2*K are the same value -1.
        packed[row,order] = ticket
        perm = rng.permuted(index,axis=1)
        held = claim[row,perm]
        pos = np.cumsum(~held,axis=1,dtype=np.int32)-1
        source = np.where(held,perm,packed[row,pos])
        occupied = source>=0
        source = np.maximum(source,0)

        # Locations are now indexed by the permutation. Move the substrate
        # with its location, separately from the winning controller.
        old,prior = w[row,perm],origin[row,perm]
        w = inherit(w,source,.43,occupied)
        r = inherit(r,source,.60,occupied)
        parent = origin[row,source]
        ready = (w>=0)&(r>=0)
        origin = np.where(ready,np.where(parent>0,parent,1+index+K*time),0)
        used = ready & (prior>0) & (prior!=origin)
        compatible += np.sum(used&(old==r),axis=1)
        cross += np.sum(used,axis=1)
        if time in (1,4,16):
            sorted_ids = np.sort(origin,axis=1)
            fresh = sorted_ids>0
            fresh[:,1:] &= sorted_ids[:,1:]!=sorted_ids[:,:-1]
            metrics.append(np.stack([cross,compatible,ready.sum(axis=1),fresh.sum(axis=1)],axis=1))
    return np.stack(metrics,axis=1)


def run():
    groups = [block(stream(2342756,"third engine",str(off)),min(N-off,BATCH))
              for off in range(0,N,BATCH)]
    x = np.concatenate(groups)
    rows = []
    for j,t in enumerate([1,4,16]):
        for i,key in enumerate(METRICS):
            y = x[:,j,i]
            rows.append(dict(n=N,time=t,metric=key,mean=y.mean(),se=y.std(ddof=1)/np.sqrt(N)))
    table("results/assembly/vector.csv",rows)


if __name__=="__main__":
    run()
