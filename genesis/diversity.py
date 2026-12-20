"""Cross-only controls which act on the same-origin opportunity deficit."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .finite import integer
from .traffic import Blind, rates
from .conventions import Convention

ARMS = ("across","richness","uneven","both","uniform","redistribute","open")


@dataclass(frozen=True,slots=True)
class Correction:
    c: float
    richness: float
    uneven: float
    same: float
    other: float

    @property
    def visibility(self):
        return self.c*self.same + (1.-self.c)*self.other


def correct(now,previous,arm):
    """Paired shares, allowing lost but no novel labels. Empty states read nothing."""
    x,y = (np.asarray(z,dtype=float) for z in (now,previous))
    if (x.ndim!=1 or x.shape!=y.shape or not len(x) or
        not np.isfinite(x+y).all() or np.any(x<0) or np.any(y<0) or
        np.any((x>0)&(y==0)) or arm not in ARMS):
        raise ValueError("bad carriers or correction")
    if x.sum()==0:
        return Correction(0.,0.,0.,0.,0.)
    k = len(x)
    c = min(1.,float((x/x.sum())@(y/y.sum())))
    r = np.count_nonzero(y)
    a = 1./r-1./k
    d = c-1./r
    if arm=="uniform":
        return Correction(c,a,d,1.-1./k,1.-1./k)
    if arm=="open":
        return Correction(c,a,d,1.,1.)
    delta = {"richness":a,"uneven":d,"both":c-1./k}.get(arm,0.)
    same = min(delta/c,1.) if delta>0 and c>0 else 0.
    other = max(0.,1.+delta/(1.-c)) if delta<0 and c<1. else 1.
    return Correction(c,a,d,same,other)


def minimum(rule: Convention,service: Blind=Blind()):
    """Numerical smallest richness allowing a positive cross-only equilibrium.

    A tangency also admits an equilibrium. The integer calculation here is
    exploratory at near equalities. Use a rigorous bracket for a sharp claim.
    """
    a,b = rates(rule)
    h = service.boundary(a).slope/b
    if h>=1.:
        return None
    return int(np.ceil(1./(1.-h)))


def equilibria(k,rule: Convention,service: Blind=Blind()):
    k = integer(k,"richness",1)
    return service.roots(*rates(rule,1.-1./k))
