"""Critical placement on two pairs of matched simple access graphs."""
from __future__ import annotations

from dataclasses import dataclass
from math import log,sqrt

import numpy as np
from scipy.stats import chi

from .conventions import Convention
from .regular import adjacency
from .saddle import coefficients,physical,Scales
from .traffic import Blind

GRAPHS = ("triples","squares","bipartite","prism")
# (number of labels, degree, maximum clique, positive multiplicity off constants)
PROPERTIES = dict(triples=(36,33,12,0),squares=(36,33,18,9),
                  bipartite=(6,3,2,0),prism=(6,3,3,1))


def graph(name):
    if name in GRAPHS[:2]:
        return adjacency(name)
    j = np.arange(6)
    cross = (j[:,None]//3!=j//3)
    if name=="bipartite":
        return cross.astype(float)
    if name=="prism":
        return (((~cross)&(j[:,None]!=j))|(cross&(j[:,None]%3==j%3))).astype(float)
    raise ValueError("graph")


def contrast(name,x):
    """sqrt(k) times leading projection norm. Only defined for growing directions."""
    p = np.asarray(x)
    if p.shape[-1]!=PROPERTIES[name][0]:
        raise ValueError("label length")
    if name=="prism":
        return np.abs(p[...,:3].sum(-1)-p[...,3:].sum(-1))
    if name=="squares":
        u = p.reshape(*p.shape[:-1],9,2,2).sum(-1)
        return 3.*np.linalg.norm(u[...,0]-u[...,1],axis=-1)
    raise ValueError("no positive contrast")


def stats(name,p,w):
    """Exposure, potential, amplitude. p,w are share vectors."""
    A = graph(name)
    e = ((p@A)*w).sum(-1)
    G = ((p@A)*p).sum(-1)-.5*abs(p-w).sum(-1)**2
    s = contrast(name,p) if PROPERTIES[name][3] else np.zeros_like(G)
    return e,G,s


@dataclass(frozen=True,slots=True)
class Critical:
    name: str
    rule: Convention
    service: Blind
    scalar: Scales
    k: int
    degree: int
    omega: int
    modes: int
    H: float
    r: float
    sd: float

    @property
    def rho(self):
        return self.degree/self.k

    @property
    def opposite(self):
        return GRAPHS[GRAPHS.index(self.name)^1]

    def shift(self,K,d):
        if not self.modes or K<=0 or d<=0:
            raise ValueError("no positive amplitude")
        return log(d*sqrt(K)/(sqrt(self.k)*self.sd))

    def cdf(self,K,d,t):
        """Linear early-growth prediction for cumulative incidence."""
        return chi.sf(np.exp(self.shift(K,d)-log(self.r)*t),self.modes)

    def crossing(self,K,d,q):
        return (self.shift(K,d)-log(chi.isf(q,self.modes)))/log(self.r)


def critical(rule,service,name):
    k,d,o,modes = PROPERTIES[name]
    z = coefficients(rule,service)
    p = physical(rule,z.B,d/k)
    b = z.B*k/d
    if not modes:
        return Critical(name,p,service,z,k,d,o,modes,0.,1.,0.)
    # In both test graphs mu=+1 with the given multiplicity.
    n,P = z.theta,z.load
    V0 = z.V/n+z.B**2*n*n*(1.-n)
    H = (n*V0/k-b*b*n**3/k**3)/P**2+(1.-n/P)/(k*n)
    c = b*n/(k*(z.a+z.B*n))
    r = .5*(1.+sqrt(1.+4*c))
    sd = sqrt(H*r*r/((2*r-1)**2*(r*r-1.)))
    return Critical(name,p,service,z,k,d,o,modes,H,r,sd)
