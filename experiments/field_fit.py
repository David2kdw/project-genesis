"""I3. Likelihood profiles on the six public count histograms.

Exploratory optimizers produce feasible candidates. field_bounds.py verifies
particular candidates and bounds the room for improvement independently.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import itertools
import json
from math import comb
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.special import gammaln
from scipy.stats import beta

from .common import table

OUT = Path("results/field")
DATA = Path("data/visits/histograms.json")
# Text reference HH23 v1 Table 1. Rounded figures, ZINc unless marked.
# (mu, r, c, psi, AIC); for blue jay check ZIB, four-parameter result omitted.
REPORTED = dict(fisher=(.93,.49,.51,.154,626.9),
                bluejay=(.22,1.,0.,.723,168.1),
                catbird=(.60,.42,.19,.421,139.1),
                yellowthroat=(.93,.47,.56,.775,222.9),
                treeswallow=(.75,.45,.61,.682,196.4),
                songsparrow=(1.01,.37,.90,.678,184.7))
BND = ((1e-6,1.5), (1e-6,12.), (.01,.99))
STARTS = ((.18,.5,.35), (.001,1.,.27), (.035,3.,.1),
          (.42,.13,.61), (.14,.015,.72), (.01,.55,.48))


def read_data():
    return {k:np.array(v, dtype=int) for k,v in json.loads(DATA.read_text()).items()}


class VisitCount:
    """Positive series for a binomial mixture over the persistent count J.

    theta = [a, b, q], a = q * mean transients. Truncate at J=84.
    A derivative with respect to b uses the Poisson forward difference.
    """
    def __init__(self, m, last=84):
        self.m = m
        self.j = np.arange(last+2, dtype=float)
        self.lfact = gammaln(self.j[:-1]+1)
        self.k = np.arange(m+1)
        self.k0 = np.maximum(0, self.k-1)
        self.r = m-self.k
        self.choose = np.array([comb(m,int(k)) for k in self.k],float)

    def conditional(self, theta):
        a,b,q = theta
        if not (a >= 0 and b >= 0 and 0 < q <= 1):
            raise ValueError("invalid observation parameter")
        if b == 0:
            mass = np.zeros_like(self.lfact)
            mass[0] = 1.
        else:
            mass = np.exp(-b + self.j[:-1]*np.log(b)-self.lfact)
        if q == 1:
            z = np.full_like(self.j,np.inf)
            z[0] = a
        else:
            z = a - self.j*np.log1p(-q)
        # Fold exp(-z*(m-k)) into Bernstein probabilities. The endpoint
        # formula also covers z=infinity.
        u = -np.expm1(-z[:,None])
        e = np.exp(-z[:,None])
        g = self.choose*(e**self.r)*(u**self.k0)
        matrix = g*np.where(self.k==0, 1., u)
        values = mass@matrix[:-1]
        da = (g*self.k*e - matrix*self.r)[:-1]
        db = mass@(matrix[1:] - matrix[:-1])
        if q < 1:
            dq = (mass*self.j[:-1])@da/(1.-q)
        else:
            # Only J=1 gives a nonzero one-sided derivative.
            dq = np.zeros_like(values)
            dq[-1] = mass[1]*self.m*np.exp(-a)
            dq[-2] = -dq[-1]
        return values, np.stack((mass@da,db,dq))

    def nll(self, theta, y, psi, gradient=True):
        p, g = self.conditional(theta[:3])
        if psi is None:
            psi = theta[3]
            gpsi = p.copy()
            gpsi[0] -= 1.
            g = np.vstack((psi*g,gpsi))
        else:
            g *= psi
        p *= psi
        p[0] += 1.-psi
        nz = y>0
        if not np.all(p[nz]>0):
            raise ArithmeticError("positive counts with zero probability")
        val = float(-y[nz]@np.log(p[nz]))
        if not gradient:
            return val
        return val, -(g[:,nz]@(y[nz]/p[nz]))


def rounded_check(name, y, model):
    mu,r,c,psi,aic = REPORTED[name]
    theta = (mu*(1-c)*r,mu*c,r)
    k = 2 if name == "bluejay" else 4
    loss = model.nll(theta,y,psi,False)
    return dict(name=name, model="ZIB" if k==2 else "ZINc", m=len(y)-1, n=y.sum(),
                zeros=y[0], mu=mu, q=r, c=c, psi=psi, aic_printed=aic,
                aic_rounded=2*(loss+k), difference=2*(loss+k)-aic)


def search(y, model, psi, guesses):
    bounds = BND + ((.001,1.),) if psi is None else BND
    trials = []
    for start in guesses:
        r = minimize(model.nll,start,args=(y,psi),method="L-BFGS-B",jac=True,
                     bounds=bounds,options={"maxiter":450,"ftol":2e-14,"gtol":2e-8,"maxls":45})
        trials.append(r)
    good = [t for t in trials if np.isfinite(t.fun)]
    if not good:
        raise ArithmeticError("no finite candidates")
    best = min(good,key=lambda r:r.fun)
    near = sum(r.fun-best.fun < 1e-5 for r in good)
    a,b,q = best.x[:3]
    if psi is None:
        psi = best.x[3]
    mu = b+a/q
    return dict(psi=round(float(psi),11), a=round(float(a),11),
                b=round(float(b),11), q=round(float(q),11),
                mu=mu,c=b/mu, nll=best.fun, starts=len(trials),
                fail=sum(not r.success for r in trials),
                best_status=best.status, near_best=near,
                bound_mask="".join("L" if x-lo<1e-7 else "U" if hi-x<1e-7 else "."
                                   for x,(lo,hi) in zip(best.x,bounds)))


def fit_one(item):
    name,y = item
    model = VisitCount(len(y)-1)
    obs = 1 - y[0]/y.sum()
    free = [(a,b,q,p) for a,b,q in STARTS for p in ((1+obs)/2,min(.999,obs+.01),.995)]
    best = search(y,model,None,free)

    def coords(f):
        return f["a"],f["b"],f["q"]
    previous = coords(best)
    profile = []
    for j in range(1,101):
        r = search(y,model,j/100,[*STARTS,previous,coords(best)])
        previous = coords(r)
        profile.append(dict(name=name,**r))
    # Try to improve the reference with starts placed on the profile.
    best = search(y,model,None,free+[
        (*coords(z),z["psi"]) for z in sorted(profile,key=lambda z:z["nll"])[:5]])
    for r in profile:
        r["excess"] = r["nll"]-best["nll"]
    # Exact one-sided binomial bound for any recovery. Bonferroni across 6.
    alpha = .05/len(REPORTED)
    k = int(y[1:].sum())
    lo = beta.ppf(alpha,k,y[0]+1) if k else 0.
    report = dict(name=name, m=model.m, n=y.sum(), ever=obs, lower95_family=lo,
                  **best, min_grid_excess=min(t["excess"] for t in profile))
    print(name,report["nll"],report["psi"],sum(t["fail"] for t in profile),flush=True)
    return report,profile,rounded_check(name,y,model)


def sensitivity(counts):
    """Scenarios only. Illustrate restoration to n=50 with 26 positives."""
    head = VisitCount(len(counts)-1)
    for i,j in itertools.combinations_with_replacement(range(1,len(counts)),2):
        v = counts.copy()
        v[i] += 1
        v[j] += 1
        result = search(v,head,None,[(*s,p) for s in STARTS for p in (.54,.75,.99)])
        aic = rounded_check("songsparrow",v,head)["aic_rounded"]
        yield dict(first=i,second=j,aic_printed_fit=aic,**result)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers",type=int,default=1)
    ns = ap.parse_args()
    data = read_data()
    with ProcessPoolExecutor(ns.workers) as pool:
        fit = list(pool.map(fit_one,data.items()))
    table(OUT/"candidates.csv",(v[0] for v in fit))
    table(OUT/"profiles.csv",(row for v in fit for row in v[1]))
    table(OUT/"rounded.csv",(v[2] for v in fit))
    table(OUT/"scenarios.csv",sensitivity(data["songsparrow"]))


if __name__ == "__main__":
    main()
