"""Fix the H2 forecasts and statistics before drawing test histories."""
from __future__ import annotations

from dataclasses import dataclass
from math import log,sqrt,log1p
from pathlib import Path

from scipy.special import ndtr

from genesis.audience import Audience,label_test
from genesis.conventions import Convention
from genesis.traffic import Blind
from .common import table,read

OUT = Path("results/audience")


@dataclass(frozen=True)
class Cell:
    model: Audience
    K: int
    n: int
    checks: tuple
    # T values for scoring aggregate observations, full label data
    aggregate: tuple = ()
    labels: tuple = ()
    offset: int = 0

    def name(self):
        return "_".join(["prepare" if self.offset else "watch",str(self.model.k),
                         "within" if self.model.delta>0. else "across",str(self.K)])

    def start(self):
        x = self.model.initial(self.K)
        x[0] -= self.offset
        x[1] += self.offset
        if min(x)<=0:
            raise ArithmeticError("unrepresentable imbalance")
        return x

    @property
    def direction(self):
        return 1 if self.model.delta>0. else -1

    def obs_prediction(self,T,obs):
        if self.offset:
            # K**(-1/4) imbalance at both dates. Its squared norm is 2*(offset/K)**2.
            m = self.model
            shift = 2*m.b*m.delta*m.constants()["J_"+obs]*self.offset**2/self.K**1.5
            a = ndtr(abs(shift)/2)
            return dict(strength=shift,cut=shift/2,alt_mean=shift,alt_variance=1.,
                        sensitivity=a,specificity=a,accuracy=a)
        return self.model.predict(T,self.K,obs)


def cases():
    cfg = read("configs/audience.json")
    p = Convention(**cfg["rule"])
    cells = []
    for system in cfg["systems"]:
        for side in ("positive","negative"):
            k,d = system["k"],system[side]
            model = Audience(p,k,system["visibility"],d,Blind(system["retry"]))
            c = model.constants()
            for K,n in cfg[side]:
                if d>0:
                    r = c["r"]
                    a = r/((k-1)*model.b*d*c["F"]*c["J_ticket"])
                    times = tuple(round(log1p((v*a)**2*K*(r**4-1.))/(4*log(r)))
                                  for v in cfg["targets"])
                else:
                    times = tuple(round(t*K) for t in system["lengths"])
                labels = tuple(cfg["labels"])
                checks = tuple(sorted(set(times).union(labels)))
                cells.append(Cell(model,K,n,checks,times,labels))
            for K,n in cfg["prepare"]:
                amp = sqrt(cfg["prepare_strength"]/(2*model.b*abs(d)*c["J_ticket"]))
                offset = round(K**.75*amp)
                cells.append(Cell(model,K,n,(1,),(1,),offset=offset))
    if (len(set(c.name() for c in cells))!=len(cells) or
            any(c.n%cfg["block"] or min(c.checks)<1 for c in cells)):
        raise ArithmeticError("incorrect cell configuration")
    return cfg,cells


def bias_forecast(cell,T):
    """The occupancy-only score without the bias correction, at the same cut."""
    c = cell.model.constants()
    f = cell.obs_prediction(T,"people")
    shift = c["bias"]*sqrt(T/(cell.K*c["U"]))
    spec = ndtr(shift-f["cut"])
    sens = ndtr(f["cut"]-shift-f["alt_mean"])
    return dict(shift=shift,cut=f["cut"],null_mean=shift,alt_mean=f["alt_mean"]+shift,
                sensitivity=sens,specificity=spec,accuracy=.5*(sens+spec))


def predictions():
    _,cells = cases()
    obs,labels,bias,pars = [],[],[],[]
    for cell in cells:
        m = cell.model
        c = m.constants()
        spec = dict(case=cell.name(),k=m.k,K=cell.K,replicates=cell.n)
        extra = {key:c.get(key) for key in ("r","l","F","lag","alpha")}
        pars.append(dict(**spec,visibility=m.visibility,delta=m.delta,home=m.home,
                         other=m.other,retry=m.service.retry,a=m.a,b=m.b,
                         offset=cell.offset,first=cell.start()[0],
                         **{k:v for k,v in c.items() if k not in extra},**extra))
        for T in cell.aggregate:
            for measure in ("ticket","people"):
                obs.append(dict(**spec,T=T,observable=measure,direction=cell.direction,
                                **cell.obs_prediction(T,measure)))
            if cell.direction<0 and not cell.offset:
                bias.append(dict(**spec,T=T,**bias_forecast(cell,T)))
        for T in cell.labels:
            labels.append(dict(**spec,T=T,**label_test(m,T)))
    for filename,rows in (("parameters",pars),("forecasts",obs),
                          ("visible",labels),("uncorrected",bias)):
        table(OUT/(filename+".csv"),rows)


if __name__=="__main__":
    predictions()
