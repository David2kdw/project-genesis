"""G3. Settings, numerical forecasts and first-passage brackets."""
from __future__ import annotations

from dataclasses import dataclass,replace
from math import ceil,exp,expm1,floor,log
from pathlib import Path

import numpy as np

from genesis.assembly import Scheme
from genesis.origins import transform,weights
from genesis.passage import moments
from genesis.recovery import Retention
from .common import read,table


CONFIG = Path("configs/recovery.json")
OUT = Path("results/recovery")
OBS = ("early","root","large","far","date","end")


@dataclass(frozen=True)
class Case:
    name: str
    label: str
    power: int
    H: int
    mode: str
    parameter: float
    n: int
    p: Scheme
    delta: float
    rho: float
    root: float
    date: int
    cap: int
    stop: bool
    targets: tuple[int,...]

    @property
    def rule(self):
        return replace(self.p,loss=self.delta*self.H)

    def keys(self):
        return dict(cell=self.name,label=self.label,policy="stop" if self.stop else "open",
                    power=self.power,H=self.H,mode=self.mode,n=self.n,date=self.date,cap=self.cap,
                    loss=self.delta)


def design():
    cfg = read(CONFIG)
    cases = []
    for label,mode,coef,other,n,m in cfg["laws"]:
        p = Scheme(**(cfg["shared"]|other))
        rho = p.perron()[0]
        for power in cfg["powers"]:
            H = 2**(power//2)
            if H*H!=2**power:
                raise ValueError("nonintegral root")
            t = log(H)/log(rho)
            if mode=="fixed":
                loss = coef
            elif mode=="root":
                loss = coef/H
            elif mode=="log":
                loss = -expm1(-coef/(2*t))
            else:
                raise ValueError("unknown loss schedule")
            root = rho*(1.-loss)**2
            if root<=1.:
                raise ValueError("no growing pair")
            targets = (ceil(H**.75),*(z*H for z in cfg["roots"]))
            date = floor(log(H)/log(root)) if mode=="fixed" else floor(t)
            cap = ceil(log(targets[-1])/log(root))+ceil(18./log(root))
            for off,trials in enumerate((n,m)):
                if trials:
                    name = label+("_stop_" if off else "_open_")+str(power)
                    cases.append(Case(name,label,power,H,mode,coef,trials,p,loss,
                                      rho,root,date,cap,bool(off),targets))
    return cfg,cases


def date_forecast(c,keep,scale):
    p = c.p
    law = Retention(p,keep)
    _,mu,second = moments(p,keep)
    cc = law.contact_constant()
    s = log(.25*scale)
    tr = transform(p,retain=keep,center=s,step=1,low=max(40.,-s+2.),high=max(5.,s+1.))
    phi = tr.phi[np.flatnonzero(tr.axis==s).item()]
    contacts = cc*(scale*mu)**2
    reuse = 2*(p.reset*(p.same-p.base)*cc*(scale**2)*(second-mu**2))**2/(p.d-1)
    return dict(scale=scale,active_j=scale*mu,tilted=phi,cross=contacts,
                compatible=contacts*(p.theta@p.theta),gain=contacts*p.gain,
                reuse=reuse if p.reader_law is None else None)


def origins(c,ages):
    w = 1-c.delta
    r = Retention(c.p,w)
    q = weights(c.p,retain=w,step=2,low=35.,high=82.)
    if abs(q["partition_gap"])+abs(q["probability_gap"])>1.e-8:
        raise ArithmeticError("poor transform closure")
    rate = r.rate()
    hit = -expm1(-rate)
    beta = 2*(c.p.reset*(c.p.same-c.p.base))**2/(c.p.d-1)
    alive = r.recovered()
    mean = {"later":c.p.theta@alive[:,0],"later_bad":c.p.theta@alive[:,1]}
    for a in ages:
        mean["age"+str(a)] = c.p.theta@r.recovered(length=a)[:,0]
    for j,target in enumerate(c.targets):
        z = 0. if j==0 else target/c.H
        approx = r.agreement(z if z else 1.,enabled=bool(z) and not c.stop)
        original = r.agreement(1.,enabled=False)
        row = dict(**c.keys(),setting=OBS[j],threshold=target,sigma=c.root,cc=r.contact_constant(),
                   rate=rate,hit=hit,distinct=q["distinct"]/hit,repeat=q["repeated"]/hit,
                   reuse=beta*q["repeated"]/hit if c.p.reader_law is None else None,
                   original_one=original["origin_low"],original_common=original["offset_low"],
                   **approx)
        for label,u in mean.items():
            row[label+"_low"] = u*z if not c.stop else 0.
            row[label+"_high"] = row[label+"_low"]*c.root
        yield row


def forecasts():
    cfg,cases = design()
    dates,passage = [],[]
    for c in cases:
        passage.extend(origins(c,cfg["ages"]))
        def record(model,w,scale):
            dates.append(dict(**c.keys(),method=model,**date_forecast(c,w,scale)))
        record("thinned",1.-c.delta,c.root**c.date/c.H)
        if c.mode!="fixed":
            old = c.rho**c.date/c.H
            record("ignored",1.,old)
            record("attenuated",1.,c.root**c.date/c.H)
            if c.mode=="log":
                record("limiting",1.,old*exp(-c.parameter))
    table(OUT/"date.csv",dates)
    table(OUT/"passage.csv",passage)
    print("cells",len(cases),"rows",len(passage),"launches",sum(c.n for c in cases))


if __name__=="__main__":
    forecasts()
