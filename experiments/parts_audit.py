"""Diagonal matching: exhaustive laws and empirical single-step checks."""
from __future__ import annotations

from collections import Counter,defaultdict
from dataclasses import replace
from fractions import Fraction
from itertools import permutations
from math import comb,factorial

import numpy as np

from genesis.provision import Users
from genesis.randomness import stream
from .common import table
from .parts_kernel import step
from .parts_plan import design,OUT
from .provision_reference import exhaust


CASES = [(6,(2,1,1,0),(2,0,1,2)),(5,(0,1,2,1),(1,2,2,0)),
         (5,(1,1,1,1),(1,1,1,1)),(4,(3,0,1,0),(0,2,1,0)),
         (4,(1,1,1,1),(1,1,1,1)),(4,(2,2,0,0),(0,0,0,0))]


def permutations_law(K,x,m):
    rows = tuple(i for i,a in enumerate(x) for _ in range(a))
    slots = tuple(i for i,a in enumerate(m) for _ in range(a))+(-1,)*(K-sum(m))
    ans = Counter()
    for order in permutations(slots):
        hit,usable = [0]*len(x),[0]*len(x)
        for i,j in zip(rows,order):
            hit[i] += int(j>=0)
            usable[i] += int(j>=0 and i!=j)
        ans[tuple(hit+usable)] += 1
    return {a:Fraction(v,factorial(K)) for a,v in ans.items()}


def draw(K,v,x):
    for t in range(max(0,x+v-K),min(v,x)+1):
        yield t,Fraction(comb(v,t)*comb(K-v,x-t),comb(K,x))


def collapsed_law(K,x,m):
    M = sum(m)
    ans = defaultdict(Fraction)

    def recurse(i,A,B,L,rows,out,p):
        if i==len(x):
            ans[rows+out] += p
            return
        r,c = rows[i],m[i]
        for a,u in draw(A,r,L):
            for b,v in draw(B,c,L):
                for d,w in draw(L,a,b):
                    recurse(i+1,A-r,B-c,L-a-b+d,rows,out+(r-d,),p*u*v*w)

    def matches(i,n,k,rows,p):
        if i==len(x):
            recurse(0,M,M,M,rows,(),p)
            return
        for j,v in draw(n,k,x[i]):
            matches(i+1,n-x[i],k-j,rows+(j,),p*v)

    matches(0,K,M,(),Fraction(1))
    return ans


def variation(hist,law):
    if set(hist)-set(law):
        raise ValueError("support mismatch")
    total = sum(hist.values())
    return .5*sum(abs(v-hist[k]/total) for k,v in law.items())


def check(scenario,idx,n=65536):
    K,x,m = CASES[idx]
    c = replace(scenario,h=len(x))
    exact = permutations_law(K,x,m)
    if exact!=collapsed_law(K,x,m):
        raise ArithmeticError("contact law mismatch")
    obs = step(stream(907135641,"parts_check",c.family,str(idx)),c,K,x,m,n)
    law = exhaust(Users(c.rule,((0,0),)*c.h,service=c.service),K,x,m,1.-np.eye(c.h),False)
    a = Counter(map(tuple,obs[:,:2].reshape(n,-1)))
    b = Counter(map(tuple,np.column_stack((obs[:,2].sum(1),obs[:,3]))))
    return dict(family=c.family,K=K,case=idx,n=n,contact_states=len(exact),
                contact_equal=1,contact_tv=variation(a,exact),
                transition_states=len(law),transition_tv=variation(b,law))


def main():
    _,cells,_ = design()
    selected = [c for c in cells if c.variant=="fixed12" and c.m==20]
    table(OUT/"tiny.csv",[check(c,i) for i in range(len(CASES)) for c in selected])


if __name__=="__main__":
    main()
