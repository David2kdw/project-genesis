"""Reproduce only the G histories alive without a large hit at the first cap."""
from __future__ import annotations

import numpy as np

from genesis.randomness import stream
from .assembly import as_dict, simulate
from .assembly_panel import design, OUT
from .assembly_sample import load
from .common import table


def extend(c,cfg,idx,k,deadline):
    block = cfg["block"]
    pos = idx//block*block
    rng = stream(cfg["seed"],"G finite assembly",c.name,str(pos))
    opts = dict(thresholds=c.thresholds,placement=c.placement,wait_for_times=True)
    if idx-pos:
        prev = simulate(rng,c.rule,c.K,idx-pos,c.cap,times=[c.date],**opts)
        np.testing.assert_array_equal(prev[-1],k[idx-1])
    z = simulate(rng,c.rule,c.K,1,deadline,times=[c.date,c.cap],**opts)[0]
    np.testing.assert_array_equal(z[[3,4]],k[idx,[3,4]])
    for i,t in enumerate(k[idx,:3,0]):
        if t>=0:
            np.testing.assert_array_equal(k[idx,i],z[i])
        elif 0<=z[i,0]<=c.cap:
            raise ArithmeticError("new hit in original period")
    return z


def run():
    cfg,cells = design()
    rows = []
    for c in cells:
        x = load(c)
        for j in np.flatnonzero((x[:,2,0]<0)&(x[:,-1,1]>0)):
            y = as_dict(extend(c,cfg,int(j),x,50000))
            t,n = y["time"],y["complete"]
            reason = ("empty" if y["active"][-1]==0 else "hit" if t[2]>=0 else "pending")
            rows.append(dict(cell=c.name,index=j,cap=c.cap,at_cap=n[4],active=y["active"][4],
                        early=t[0],root=t[1],large=t[2],final=t[-1],complete=n[-1],outcome=reason))
    table(OUT/"extension.csv",rows)


if __name__=="__main__":
    run()
