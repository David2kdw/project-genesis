"""D2c. Value of imperfect ages, with graph and spectral checks."""
from __future__ import annotations

import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import sqrt

import numpy as np
from scipy.optimize import brentq

from genesis.relations import Relations, variance
from .ages import NOISE, OUT, TOL, all_times, connected, select
from .common import table

ERRORS = (0,.1,.25,.4,.49,.5)
VISIBILITY = (.25,.64)


def topological(n, edges):
    """Classify vertices on circuits and follow any simple 0-to-1 path.

    Distinct from the projection test. Removal of one edge leaves its endpoints
    connected iff it participates in a circuit. Works without floating point.
    """
    neighbors = [[] for _ in range(n)]
    for j,(a,b) in enumerate(edges):
        neighbors[a].append((b,j))
        neighbors[b].append((a,j))
    def walk(start, target,omit=-1):
        stack = [(start,1<<start)]
        seen = 1<<start
        while stack:
            x,h = stack.pop()
            if x==target:
                return h
            for y,i in neighbors[x]:
                if i!=omit and not (seen>>y)&1:
                    seen |= 1<<y
                    stack.append((y,h | (1<<y)))
        return 0
    path = walk(0,1)
    if not path:
        raise ValueError("unconnected query")
    live = 0
    for i,(a,b) in enumerate(edges):
        if walk(a,b,i):
            live |= (1<<a)|(1<<b)
    return 2 if live&3 else 4 if path&live else 0


def powers(g):
    """Squared coefficients of the small-confidence response by Walsh monomials."""
    m = len(g.b)
    c = g.cycles
    x = (g.b @ g.z)[:,None]*c
    i,j = np.triu_indices(m,1)
    q = g.edge_cov[i,j,None]*(g.static[i,None]*c[j]+g.static[j,None]*c[i])
    return np.sum(x*x)/(16*(g.noise+.5)),np.sum(q*q)/(16*(g.noise+.5))


def properties(g):
    a,b = powers(g)
    return (2 if a>TOL else 4 if b>TOL else 0),a,b


class Spectrum:
    """Evaluate all fair binary masks via the restricted covariance eigenvalues."""

    def __init__(self,g):
        h = 2*all_times(len(g.b))-1
        c = g.cycles
        dc = c[None,:,:]*h[:,:,None]
        t = g.b.T @ dc
        v,U = np.linalg.eigh(np.swapaxes(t,1,2) @ t * .25)
        a = (dc.transpose(0,2,1) @ (g.b @ g.z))*.25
        b = (dc.transpose(0,2,1) @ (g.edge_cov @ (h*g.static).T).T[...,None])[...,0]*.25
        self.lam = (v-.5).ravel()
        self.x = (np.einsum("bij,bi->bj",U,a)**2/len(h)).ravel()
        self.y = (np.einsum("bij,bi->bj",U,b)**2/len(h)).ravel()
        self.noise = g.noise

    def gain(self,r,noise=None):
        """Optimal error reduction from reports with posterior second moment r."""
        k = self.noise if noise is None else noise
        return float(np.sum((r*self.x+r*r*self.y)/(k+.5+r*self.lam)))

    def naive(self,d):
        """Error reduction if the reports with confidence d are trusted completely."""
        k = self.noise+.5
        denom = k+self.lam
        return float(np.sum(2*(d*self.x+d*d*self.y)/denom -
                            (k+d*d*self.lam)*(self.x+self.y)/denom**2))

    def zero_noise(self):
        keep = (self.lam+.5)>1.e-11
        if np.max((self.x+self.y)[~keep],initial=0)>1.e-18:
            raise ArithmeticError("small eigenvalue")
        return float(np.sum((self.x[keep]+self.y[keep])/(self.lam[keep]+.5)))


@lru_cache(None)
def patterns(n):
    """All independent missing, negative and positive reports, order immaterial."""
    return (np.arange(3**n)[:,None]//(3**np.arange(n)[None,:]) % 3)-1


def erased(g):
    h = patterns(len(g.b))
    z = np.count_nonzero(h,axis=1)
    missing = len(g.b)-z
    risk = []
    for k in range(0,len(h),2048):
        risk.append(g.binary(h[k:k+2048])[1])
    loss = np.concatenate(risk)
    out = {}
    for p in VISIBILITY:
        w = (p*.5)**z * (1-p)**missing
        if abs(sum(w)-1)>1.e-10:
            raise ArithmeticError("probabilities do not sum to one")
        out[p] = float(loss @ w)
    return out


def matching(g):
    """A mixture of erasures and weak reports, all tuned to second moment 1/4."""
    # At each edge flip an independent fair regime coin. With probability 1/2
    # send an ordinary noisy bit, otherwise use an erasure channel. Each
    # individual channel is tuned to posterior second moment .25.
    h = np.array([-1.,-.5,0.,.5,1.])
    m = len(g.b)
    prob = np.array([.0625,.25,.375,.25,.0625])
    idx = np.arange(5**m)[:,None]//(5**np.arange(m)[None,:]) % 5
    w = prob[idx].prod(axis=1)
    return float(np.dot(w,g.binary(h[idx])[1]))


def evaluate(n,mask):
    edges = select(n, mask)
    g = Relations(n,edges,noise=NOISE)
    power,x,y = properties(g)
    if power != topological(n,edges):
        raise ArithmeticError("graph criterion")
    H = 2*all_times(len(edges))-1
    s = Spectrum(g)
    blind = .5+.625*g.resistance
    shared = 1+g.noise*g.resistance
    base = blind-shared
    fix = g.binary(H)[0]
    err = max(abs(s.x.sum()/(.5+NOISE)-x),abs(s.y.sum()/(.5+NOISE)-y))
    out = dict(vertices=n,mask=mask,power=power,
               weak2=x if x>TOL else 0.,weak4=y if y>TOL else 0.,
               blind=blind,shared=shared,full_gain=s.gain(1.) if power else 0.)
    gain = {}
    for p in ERRORS:
        conf = 1-2*p
        opt = g.binary(conf*H)[1].mean()
        trusting = variance(fix,g.binary_covariance(conf*H)).mean()
        err = max(err,abs(blind-opt-s.gain(conf*conf)),abs(blind-trusting-s.naive(conf)))
        if opt-trusting>TOL or opt-blind>TOL:
            raise ArithmeticError("conditional minimum")
        label = f"{round(100*p):02d}"
        out["opt_"+label] = opt
        out["trust_"+label] = trusting
        gain[round(conf*conf,8)] = blind-opt
    if err>1.e-10:
        raise ArithmeticError("spectral check")
    out["naive_break"] = (1-brentq(s.naive,0,1))/2 if power else ""
    out["shared_break"] = (1-sqrt(brentq(lambda r:s.gain(r)-base,0,1))
                           )/2 if TOL<base<s.gain(1.)-TOL else ""
    # Exclude exactly zero or numerical ties from the strict-switch class.
    limit = s.zero_noise()
    out["limit"] = limit if power else 0.
    out["noise_break"] = ""
    if TOL < base < limit-TOL:
        high = 1.
        while s.gain(1.,high)>base:
            high *= 2
        out["noise_break"] = brentq(lambda k:s.gain(1.,k)-base,1.e-11,high)
    blank = erased(g)
    for u,loss in blank.items():
        diff = (blind-loss)-gain[u]
        if (power and diff<1.e-9) or (not power and abs(diff)>TOL):
            raise ArithmeticError((n,mask,u,diff))
        out[f"erase_{round(100*u)}"] = loss
    out["mixed_25"] = ""
    if n<=4:
        out["mixed_25"] = matching(g)
        if not blank[.25]-TOL<=out["mixed_25"]<=out["opt_25"]+TOL:
            raise ArithmeticError("mixed reports")
    out["discrepancy"] = err
    return out


def connected_graphs(n):
    for mask in range(1,1<<(n*(n-1)//2)):
        if mask.bit_count()>=n-1:
            edges = select(n,mask)
            if connected(n,edges):
                yield mask,edges


def holdout():
    out = Counter()
    for mask,edges in connected_graphs(6):
        g = Relations(6,edges)
        k,x,y = properties(g)
        check = topological(6,edges)
        if k!=check:
            raise ArithmeticError((6,mask,x,y,check))
        out[len(edges),k] += 1
    return [dict(edges=m,power=k,n=v) for (m,k),v in sorted(out.items())]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--six", action="store_true", help="only check held-out six-site graphs")
    flags = parser.parse_args()
    if flags.six:
        hist = holdout()
        table(OUT/"six.csv",hist)
        print("six sites",sum(r["n"] for r in hist))
        return
    rows = [evaluate(n,mask) for n in range(2,6) for mask,_ in connected_graphs(n)]
    table(OUT/"tags.csv",rows)
    print("powers",Counter(r["power"] for r in rows))
    print("maximum residual",max(d["discrepancy"] for d in rows))


if __name__=="__main__":
    main()
