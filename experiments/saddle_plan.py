"""H4. Clock constants and predictions. All calculations precede trial scoring."""
from __future__ import annotations

from dataclasses import asdict,dataclass
from functools import lru_cache
from math import exp,inf,isclose,log
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from genesis.conventions import Convention
from genesis.passage_law import integral,mean,passage
from genesis.saddle import coefficients,useful
from genesis.traffic import Blind,binary_kl
from .common import read,table
from .passage_chain import check

OUT = Path("results/saddle")
RAW = Path("runs/saddle")


@dataclass(frozen=True)
class Cell:
    case: str
    rule: Convention
    service: Blind
    lam: float
    K: int
    start: str
    init: int
    cut: int
    B: float
    n: int

    def name(self):
        return f"{self.case}_{self.K}_{self.lam:g}_{self.start}"


def scenarios(cfg):
    for name,p in cfg["scenarios"].items():
        rule = Convention(p["d"],.95,p["setting"],p["reset"],p["success"],0.,0.)
        yield name,rule,Blind(p["retry"])


def design():
    cfg = read("configs/saddle.json")
    c = []
    for case,rule,service in scenarios(cfg):
        z = coefficients(rule,service)
        for K in cfg["K"]:
            for lam in cfg["lambda"]:
                B = z.window(K,lam)
                p = useful(rule,B)
                n = cfg["n"] if lam else cfg["critical_n"]
                if n%cfg["block"] or (lam!=0 and B==z.B):
                    raise ArithmeticError("invalid trial design")
                for start in cfg["start"]:
                    init = round(K*(cfg["high"] if start=="high" else z.theta))
                    cut = int(K*z.theta*cfg["cut_fraction"])
                    if not 0<cut<init<=K:
                        raise ValueError("initial counts")
                    c.append(Cell(case,p,service,lam,K,start,init,cut,B,n))
    return cfg,c


def scalar(cfg):
    rates = tuple(cfg["laplace"])
    starts = (inf,0.)
    for lam in cfg["lambda"]:
        exact = passage(lam,starts,rates)
        numeric = [
            ("ode",exact),
            ("outer",passage(lam,starts,rates,radius=19.,order=23,tol=4.e-12)),
            ("mesh80",check(lam,24,80,rates)),("mesh320",check(lam,56,320,rates))]
        half = quad(lambda t:exp(-2*t**3/3+2*lam*t),0.,8.,epsabs=1.e-13,epsrel=1.e-13)[0]
        for start,x,reference,i in zip(("high","center"),starts,exact,(0,1)):
            closed = .5*mean(lam)+half*half if i else mean(lam)
            for key,v in numeric:
                y = v[i]
                yield dict(lam=lam,start=start,method=key,mean=y.mean,variance=y.variance,
                           lap1=y.laplace[0],lap2=y.laplace[1],formula=closed,
                           integral=integral(lam,x),error=y.mean-closed,
                           var_diff=y.variance-reference.variance,
                           diff1=y.laplace[0]-reference.laplace[0],
                           diff2=y.laplace[1]-reference.laplace[1])


@lru_cache
def predict(lam,s):
    return passage(lam,(inf,0.),s)


def forecasts(cfg,cells):
    for c in cells:
        z = coefficients(c.rule,c.service)
        for method in ("projection","instant","independent"):
            L,D,alpha = z.alternate(ignore_delay=method=="instant",independent=method=="independent")
            # Reexpress the very same B_K in the alternate noise and time units.
            lam = c.lam*z.L/(z.D*z.alpha)*D*alpha/L
            if method=="projection":
                if not isclose(lam,c.lam,abs_tol=1.e-10):
                    raise ArithmeticError("transformed parameter")
                lam = c.lam
            scale = D*c.K**(1/3.)
            nominal = z.D*c.K**(1/3.)
            s = tuple(t*scale/nominal for t in cfg["laplace"])
            a = predict(lam,s)[int(c.start=="center")]
            start = z.start_log*log(c.K) if c.start=="center" else 0.
            end = z.end_log*log(c.K)
            leading = scale*a.mean
            exact = method=="projection"
            yield dict(case=c.case,K=c.K,lam=c.lam,start=c.start,n=c.n,method=method,
                       init=c.init,cut=c.cut,B=c.B,same=c.rule.same,info=binary_kl(c.rule.same,c.rule.base),
                       effective=lam,scale=scale,units=nominal,mean=leading,variance=a.variance*scale**2,
                       lap1=a.laplace[0],lap2=a.laplace[1],start_log=start if exact else None,
                       end_log=end if exact else None,low=leading+start if exact else None,
                       extinct=leading+start+end if exact else None)


def main():
    cfg,cells = design()
    rows = []
    for case,p,s in scenarios(cfg):
        v = coefficients(p,s)
        rows.append(dict(case=case,d=p.d,setting=p.setting,reset=p.reset,success=p.success,
                         retry=s.retry,**asdict(v),start_log=v.start_log,end_log=v.end_log,
                         critical_same=useful(p,v.B).same))
    table(OUT/"constants.csv",rows)
    table(OUT/"scalar.csv",scalar(cfg))
    table(OUT/"forecast.csv",forecasts(cfg,cells))


if __name__=="__main__":
    main()
