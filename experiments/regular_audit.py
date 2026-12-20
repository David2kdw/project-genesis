"""Test both the grouped placement sampler and an independent full matrix sampler."""
from __future__ import annotations

import numpy as np

from genesis.audience import Audience
from genesis.provision import Users
from genesis.randomness import stream
from genesis.regular import GRAPHS,KAPPA,SIZE,noise,adjacency
from . import provision,regular
from .common import table
from .regular_plan import OUT,design,Cell


def values(v):
    return v.mean(),v.std(ddof=1)/np.sqrt(len(v))


def audit(cfg,g,K,n,seed,*extra):
    x,w = Cell(g,K,"zero",n).initial()
    rule = cfg["rule"]
    B = adjacency(g)
    m = Users(rule,((0,0),)*SIZE)
    u = Audience(rule,2,KAPPA)
    density = .35
    l = density*(u.a+u.b*density*KAPPA)
    V,W,U,adj = u.noise(density,density)
    target = u.service.cover(l)
    if abs(noise(rule,density,density,1)[1]-U)>1.e-13:
        raise ArithmeticError("aggregate noise mismatch")
    v,Q = np.linalg.eigh(B)
    for method in ("grouped","matrix"):
        rng = stream(seed,"regular audit",g,method,*extra)
        if method=="grouped":
            out,y,_ = regular.simulate(rng,rule,K,g,[x,w],n,[1])
            data = dict(zip(regular.FIELDS,out[:,0].T))
            y = y[:,0,0]
        else:
            data,y = provision.simulate(rng,m,K,n,[1],x,w,B)
            data = {k:z[:,0] for k,z in data.items()}
            y = y[:,0]
            data["visible"] = data["matched"]
        trials = {"read_mean":(data["visible"],K*density*density*KAPPA),
                  "viable_mean":(data["viable"],K*l),
                  "occupied_mean":(data["active"],K*target+adj),
                  "viable_variance":((data["viable"]-K*l)**2/K,V),
                  "occupancy_variance":((data["active"]-K*target-adj)**2/K,U)}
        for mu in np.unique(v.round().astype(int)):
            if mu==33:
                continue
            basis = Q[:,v.round()==mu]
            score = y@basis/np.sqrt(K)/target
            estimate = np.mean(score*score,1)
            expected,_ = noise(rule,density,density,mu)
            trials[f"power_{mu}"] = (estimate,expected)
        for key,(z,x0) in trials.items():
            mean,se = values(z)
            yield dict(graph=g,method=method,K=K,n=n,measure=key,target=x0,mean=mean,
                       mcse=se,standard=(mean-x0)/se)


def main():
    cfg,cells = design()
    rows = [r for g in GRAPHS for r in audit(cfg,g,**cfg["audit"])]
    table(OUT/"audit.csv",rows)


if __name__=="__main__":
    main()
