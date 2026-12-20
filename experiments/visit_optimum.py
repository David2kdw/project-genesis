"""I4g. Integer certificates for arbitrary first-hit laws with H_j=1/(j+1).

Floating-point linear programming proposes cuts only. Verification requires
the downward integer dynamic program and rational evaluation of its survivors.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
import json
from math import floor

import numpy as np

from .common import table
from .visit_grid import OUT

B = 128
SCALE = 10**13
INF = 10**17


@lru_cache(maxsize=20000)
def worst(n):
    """Exact worst raw loss. H_1 <= 1/2 removes interior clamping."""
    best = None
    for late in (False,True):
        c = Q(int(late),len(n)+1)
        a,b,w = Q(0),c*c,Q(0)
        for j,count in enumerate(n,1):
            s = Q(1,j)-c
            u = Q(1,int(count))
            a += (u-w)*s
            b -= (u-w)*s*s
            w = u
        p = min(Q(1),-a/(2*b)) if b<0 else Q(1)
        best = max(best or (Q(-1),Q(0),False),((a+b*p)*p,p,late))
    return best


@lru_cache(maxsize=2048)
def coefficients(j,p,late):
    if not 0<=p<=1 or late not in (True,False):
        raise ValueError("witness")
    c = Q(int(late),j+1)
    f = [p*(Q(1,i)-c) for i in range(1,j+1)]
    v = [x*(1-x) for x in f]+[Q(0)]
    return ((p*c)**2,*(a-b for a,b in zip(v,v[1:])))


def aggregate(j,law):
    if sum(a for a,p,l in law)!=1 or any(a<=0 for a,p,l in law):
        raise ValueError("mixture")
    return [sum(a*coefficients(j,p,l)[i] for a,p,l in law) for i in range(j+1)]


@dataclass
class Bound:
    budget: int
    size: int
    offset: int
    cost: np.ndarray
    after: np.ndarray

    @property
    def lower(self):
        return self.offset+int(self.after[0,self.budget,self.budget])

    def under(self,limit):
        """Enumerate only profiles whose average rounded cost can meet limit."""
        def walk(i,b,k,left,n):
            if i==self.size:
                yield n
                return
            if self.after[i,b,k]>left:
                return
            for u in range(1,min(k,b-self.size+i+1)+1):
                rest = left-int(self.cost[i,u])
                if self.after[i+1,b-u,u]<=rest:
                    yield from walk(i+1,b-u,u,rest,n+(u,))
        yield from walk(0,self.budget,self.budget,limit-self.offset,())


def bound(j,law,budget=B):
    if not 1<=j<=budget<=256:
        raise ValueError("bounded native integers")
    off,*coef = aggregate(j,law)
    cost = np.zeros((j,budget+1),np.int64)
    for i,z in enumerate(coef):
        # Includes negative coefficients. Python // is mathematical floor.
        cost[i,1:] = [z.numerator*SCALE//(z.denominator*k) for k in range(1,budget+1)]
    dp = np.zeros((j+1,budget+1,budget+1),np.int64)
    U = np.arange(budget+1)
    ix = U[:,None]-U
    for i in range(j-1,-1,-1):
        raw = dp[i+1,ix,U]+cost[i]
        raw[:,0] = INF
        raw[ix<j-1-i] = INF
        np.minimum.accumulate(raw,axis=1,out=dp[i])
    return Bound(budget,j,floor(off*SCALE),cost,dp)


def proposed_cut(j,profiles,worlds):
    from scipy.optimize import linprog
    a = np.array([[float(x) for x in coefficients(j,p,l)] for p,l in worlds])
    w = np.array([[1.,*(1./k for k in x)] for x in profiles])
    mat = w@a.T
    r = linprog(np.r_[np.zeros(len(a)),-1.],A_ub=np.c_[-mat,np.ones(len(w))],
                b_ub=np.zeros(len(w)),A_eq=np.array([[1.]*len(a)+[0.]]),b_eq=[1.],
                options={"dual_feasibility_tolerance":1.e-9,"primal_feasibility_tolerance":1.e-9})
    if not r.success:
        raise ArithmeticError(r.message)
    x = [max(0,round(1.e8*z)) for z in r.x[:-1]]
    return [(Q(k,sum(x)),p,l) for k,(p,l) in zip(x,worlds,strict=True) if k>0]


def solve(j,incumbent,b=B):
    laws = [(Q(i,4),l) for i in (2,3,4) for l in (False,True)]
    candidates = [(b//j,)*j]
    best,target = incumbent,worst(incumbent)[0]
    lower,cut = -1,None
    for _ in range(80):
        mix = proposed_cut(j,candidates,laws)
        dp = bound(j,mix,b)
        if dp.lower>lower:
            cut,lower = mix,dp.lower
        if lower>floor(target*SCALE):
            break
        n = next(dp.under(dp.lower))
        val,p,l = worst(n)
        if val<target:
            target,best = val,n
        caught = True
        if (p,l) not in laws:
            laws.append((p,l))
            caught = False
        if n not in candidates:
            candidates.append(n)
            caught = False
        if caught:
            break
    return best,cut


def search(b=B):
    best = min(((b//j,)*j for j in range(1,b+1)),key=worst)
    cuts = {}
    for j in range(1,b+1):
        # A distribution with no hits later than date j is a valid
        # lower bound for any longer schedule via its initial counts.
        stop = [(Q(1),Q(3,4),False)]
        if bound(j,stop,b).lower>floor(SCALE*worst(best)[0]):
            cuts[j] = stop
            break
        best,law = solve(j,best,b)
        dp = bound(j,law,b)
        kept = 0
        for n in dp.under(floor(SCALE*worst(best)[0])):
            if worst(n)[0]<worst(best)[0]:
                best = n
            kept += 1
        print(j,kept,dp.lower/SCALE,float(worst(best)[0]),best,flush=True)
        cuts[j] = law
    return best,cuts


def archive(n,cuts,b=B):
    loss,p,l = worst(n)
    doc = dict(budget=b,scale=SCALE,profile=n,risk=str(loss),adverse_fraction=str(p),
               adverse_late=l,cuts=[[[str(x),str(pi),late] for x,pi,late in cuts[j]]
                                  for j in range(1,len(cuts)+1)])
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/"optimum.json").write_text(json.dumps(doc,indent=2)+"\n")


def verify():
    doc = json.loads((OUT/"optimum.json").read_text())
    n,cuts = tuple(doc["profile"]),doc["cuts"]
    target = Q(doc["risk"])
    if not (doc["budget"]==B and doc["scale"]==SCALE and 1<=len(cuts)<=B and
            sum(n)<=B and n[-1]>0 and all(a>=b for a,b in zip(n,n[1:])) and
            worst(n)==(target,Q(doc["adverse_fraction"]),doc["adverse_late"])):
        raise ArithmeticError("incumbent")
    limit = floor(SCALE*target)
    tied,records = [],[]
    for j,row in enumerate(cuts,1):
        law = [(Q(x),Q(p),l) for x,p,l in row]
        dp = bound(j,law)
        kept = 0
        for candidate in dp.under(limit):
            value = worst(candidate)[0]
            if value<target:
                raise ArithmeticError("better profile found")
            if value==target:
                tied.append(candidate)
            kept += 1
        if j==len(cuts)<B and (dp.lower<=limit or any(l for _,_,l in law)):
            raise ArithmeticError("no certificate for longer schedules")
        records.append(dict(length=j,lower=dp.lower/SCALE,retained=kept,
                            laws=len(law),terminal=int(j==len(cuts))))
    if n not in tied:
        raise ArithmeticError("wrong bound")
    table(OUT/"optimum.csv",records)
    print("verified",target,float(target),len(tied),"optima",tied[:10])


if __name__=="__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--search",action="store_true")
    if ap.parse_args().search:
        archive(*search())
    verify()
