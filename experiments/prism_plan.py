"""H4d. Locate finite deterministic thresholds before stochastic tests."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import replace
from math import ceil,log,sqrt
from pathlib import Path

from scipy.special import ndtr

from genesis.prism import scales
from genesis.traffic import rates
from .common import read,table
from .critical_plan import Cell
from .prism_certificate import enclose

OUT = Path("results/prism")


def name(setting,K,profile):
    return f"x{int(round(100*setting))}_{K}_{profile}"


def linear(a,gap,steps):
    """Equivalent sd at the anchor along the actual balanced trajectory."""
    n = m = a.z.theta
    p,S = a.rule_at(gap),a.critical.service
    base,b = rates(p)
    k = 6
    x,y,z = 0.,0.,0.
    l,r = 1.,0.
    for _ in range(steps):
        A = base+b*m/2
        P = n*A
        f = S.cover(P)
        j = p.base+(p.same-p.base)*m/2
        V = A+2.*p.success**2*p.reset*j*(1.-p.setting)-A*A
        D = (n*V/k-b*b*n*n*m/k**3)/(P*P)+(1.-f/P)/(k*f)
        C = b*m/(k*A)
        x,y,z = x+2*C*y+C*C*z+k*D,x+C*y,x
        l,r = l+C*r,l
        n,m = f,n
    return sqrt(x)/l


def spec(job):
    cfg,setting,K,profile = job
    tag = name(setting,K,profile)
    a = scales(setting)
    target = cfg["profiles"][profile]
    requested = a.gap(K) if target is None else a.calibrate(K,target)
    source = f"{a.rule_at(requested).same:.{cfg['digits']}f}"
    B = rates(replace(a.critical.rule,same=float(source)),.5)[1]
    gap = a.z.B-B
    cut = a.cut(gap)
    bracket = enclose(str(setting),source,cut)
    lower = bracket["lower"]/bracket["denominator"]
    upper = bracket["upper"]/bracket["denominator"]
    t,l,n = a.reference(gap,cfg["reference"])
    sd = linear(a,gap,t)
    A,J = a.expansion(gap)
    base = ceil((1./(2*a.J)+a.z.end_log)*log(K))
    return dict(id=tag,setting=setting,K=K,profile=profile,same=source,n=cfg["n"],base_time=base,
                target=target,B=B,delta=gap,multiple=gap/a.gap(K),N=t,density=n,log_gain=l,
                leading=A,gain=J,duration_residual=t-A,gain_residual=l-J,
                log_product=log(cut)+l,cut=cut,sd=a.sigma,approx_sd=sd,
                prediction=a.predicted(K,cut),pred_low=a.predicted(K,upper),
                pred_high=a.predicted(K,lower),linear=2*ndtr(-cut*sqrt(K)/sd)),dict(id=tag,**bracket)


def design():
    cfg = read("configs/prism.json")
    return prepare(cfg,OUT/"predictions.csv")


def prepare(cfg,path):
    if cfg["n"]%cfg["block"]:
        raise ArithmeticError("incomplete blocks")
    with path.open() as f:
        index = {r["id"]:r for r in csv.DictReader(f)}
    cells = {}
    for setting in cfg["settings"]:
        a = scales(setting)
        for K in cfg["K"]:
            for profile in cfg["profiles"]:
                tag = name(setting,K,profile)
                q = index[tag]
                g = replace(a.critical,rule=replace(a.critical.rule,same=float(q["same"])))
                b = rates(g.rule)[1]
                base = int(q["base_time"])
                times = tuple(i*base for i in cfg["times"])
                if (abs(b/2-float(q["B"]))>1.e-10 or int(q["n"])!=cfg["n"]
                    or int(q["K"])!=K or q["profile"]!=profile or float(q["setting"])!=setting):
                    raise ArithmeticError("prepared parameters")
                cells[tag] = Cell(g,K,cfg["n"],base,times,round(K*g.scalar.theta/6),
                                  int(K*cfg["low"]*g.scalar.theta),(.1,.25,.5),
                                  .5*(g.scalar.B/b+2./3.),ceil(K*g.scalar.theta))
    if set(cells)!=set(index):
        raise ValueError("forecast and cells differ")
    return cfg,cells,index


def plan(cfg,workers,directory):
    jobs = [(cfg,x,K,h) for x in cfg["settings"] for K in cfg["K"] for h in cfg["profiles"]]
    with ProcessPoolExecutor(workers) as pp:
        rows = list(pp.map(spec,jobs))
    estimates,witnesses = zip(*rows)
    table(directory/"predictions.csv",estimates)
    table(directory/"brackets.csv",witnesses)
    return prepare(cfg,directory/"predictions.csv")


def run(workers):
    plan(read("configs/prism.json"),workers,OUT)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    run(p.parse_args().workers)
