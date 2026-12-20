"""Deterministic H2d predictions and evaluation of the first aggregate law."""
from __future__ import annotations

from pathlib import Path

from scipy.special import ndtri

from genesis.audience import Audience
from genesis.panels import coefficients,design,ticket_parts,seated_parts,information,tv_constant
from genesis.traffic import Blind
from .common import table
from .audience_plan import cases

OUT = Path("results/panels")


def systems():
    p = [c.model for c in cases()[1] if c.K==256 and c.direction>0]
    # Symmetric additional contrast, away from a filter boundary.
    return sorted(p+[Audience(p[0].rule,5,.55,.52,Blind(.75))],key=lambda m:m.k)


def predictions():
    for m in systems():
        for opposite in (False,True):
            for T in (1,2,3):
                for obs in ("ticket","people"):
                    p,c = design(m,opposite,obs,T)
                    need = (2*ndtri(.75))**2/c if c else None
                    yield dict(k=m.k,kappa=m.visibility,delta=m.delta,eta=m.service.retry,
                               compare="sign" if opposite else "zero",T=T,obs=obs,p=p if c else None,
                               info=c,panels75_per_Kp=need,**coefficients(m))


def single():
    for m in systems():
        for K in (24,48,96,192,384,768,1536):
            ticket = ticket_parts(m,K)
            counts = seated_parts(ticket,K,m.service.retry)
            for opposite in (False,True):
                for obs,parts in (("ticket",ticket),("people",counts)):
                    scores = information(parts,opposite)
                    p,c = design(m,opposite,obs,1)
                    tv = tv_constant(m,opposite,obs)
                    yield dict(k=m.k,compare="sign" if opposite else "zero",obs=obs,
                               K=K,initial=int(m.initial(K).sum()),**scores,
                               p=p if c else None,pred_quad=c/K**p,
                               pred_tv=tv/K**(.5*p),
                               quad_ratio=scores["quad"]*K**p/c if c else None,
                               tv_ratio=scores["tv"]*K**(.5*p)/tv if tv else None)
            print(m.k,K,flush=True)


if __name__=="__main__":
    table(OUT/"predictions.csv",predictions())
    table(OUT/"single.csv",single())
