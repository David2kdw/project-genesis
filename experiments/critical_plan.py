"""H4b. Deterministic predictions from the critical graph calculation."""
from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from genesis.conventions import Convention
from genesis.regular_clock import critical,Critical,PROPERTIES
from genesis.traffic import Blind
from .common import read,table
from .passage_chain import cdf

OUT = Path("results/critical_graphs")
RAW = Path("runs/critical_graphs")
MARKS = ("small","large","moving")


@dataclass(frozen=True)
class Cell:
    model: Critical
    K: int
    n: int
    units: float
    times: tuple[int,...]
    per: int
    low: int
    crossing: tuple[float,...]
    level: float
    hurdle: int

    def name(self):
        return f"{self.model.name}_{self.K}"


def settings(cfg):
    rule = Convention(**cfg["rule"],same=.95,local=0.,change=0.)
    for name in cfg["graphs"]:
        service = Blind(cfg["retry"][str(PROPERTIES[name][0])])
        yield critical(rule,service,name)


def design():
    cfg = read("configs/critical_graphs.json")
    if cfg["n"]%cfg["block"]:
        raise ValueError("batch size")
    cases = []
    for g in settings(cfg):
        z = g.scalar
        delta = 1.-1./g.omega-g.rho
        if not g.modes and abs(delta)>1.e-12:
            raise ArithmeticError("unexpected clique")
        for K in cfg["K"]:
            u = z.D*K**(1./3.)
            per = round(K*z.theta/g.k)
            cut = int(K*z.theta*cfg["low"])
            d,b,h = cfg["ramp"]
            times = tuple(round(t*u) for t in cfg["units"])
            levels = (*cfg["cuts"],d*(K/b)**h)
            cases.append(Cell(g,K,cfg["n"],u,times,per,cut,levels,g.rho+cfg["gap"]*delta,
                              math.ceil(K*z.theta)))
    return cfg,cases


def quantiles(cases):
    for c in cases:
        g = c.model
        if not g.modes:
            continue
        for key,d in zip(MARKS,c.crossing):
            for q in (.1,.5,.9):
                t = g.crossing(c.K,d,q)
                step = max(0,math.ceil(t))
                if step>c.times[-1]:
                    raise ArithmeticError("quantile beyond observation")
                yield dict(graph=g.name,K=c.K,measure=key,cutoff=d,q=q,theory=t,t=step,
                           chance=g.cdf(c.K,d,step))


def survival(cfg):
    for mesh,R,period,terms in [(60,24,32.,512),(180,40,32.,768),(360,64,36.,1152)]:
        times = cfg["units"]
        a,b,err = cdf(0.,times,R=R,mesh=mesh,period=period,terms=terms)
        for i,t in enumerate(times):
            yield dict(mesh=mesh,R=R,period=period,terms=terms,t=t,high=1.-a[i],center=1.-b[i],
                       high_check=err[0,i],center_check=err[1,i])


def main():
    cfg,cases = design()
    rows = []
    for g in settings(cfg):
        z = g.scalar
        rows.append(dict(graph=g.name,k=g.k,degree=g.degree,rho=g.rho,clique=g.omega,
                         retry=g.service.retry,same=g.rule.same,B=z.B,theta=z.theta,U=z.U,
                         D=z.D,modes=g.modes,H=g.H or None,r=g.r,sd=g.sd or None,
                         fixed=.5/math.log(g.r) if g.modes else None,
                         moving=.375/math.log(g.r) if g.modes else None))
    table(OUT/"constants.csv",rows)
    table(OUT/"inputs.csv",[dict(cell=c.name(),K=c.K,n=c.n,per=c.per,cut=c.low,hurdle=c.hurdle,
                               level=c.level,scale=c.units,**{f"date{q}":t
                               for q,t in zip(cfg["units"],c.times)}) for c in cases])
    table(OUT/"quantiles.csv",quantiles(cases))
    table(OUT/"survival.csv",survival(cfg))


if __name__=="__main__":
    main()
