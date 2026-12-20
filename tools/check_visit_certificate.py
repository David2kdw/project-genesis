"""Independent exact verifier of results/visit_grid/optimum.json (stdlib only).

No search solver, floating arithmetic or project modules. The one analytical
input is the reduction in docs/theory/visit-risk.md §1. For reciprocal H
with H_1=1/2, every j>=2 has F_j=pi*(H_{j-1}-c) at the maximizing law,
so for each endpoint c we need only maximize one quadratic.
"""
from fractions import Fraction as Q
from functools import lru_cache
import json
from math import lcm
from pathlib import Path


def check(ok,detail):
    if not ok:
        raise ValueError(detail)


def law(depth,late):
    # Conditional distribution among the eligible. All last mass not
    # retained at the endpoint is instead assigned to date depth.
    survival = [Q(1,j+1) for j in range(depth)]+[Q(int(late),depth+1)]
    probs = [x-y for x,y in zip(survival,survival[1:])]
    square = [x*(x+2*sum(probs[i+1:])) for i,x in enumerate(probs)]
    return probs,square,survival[-1]**2


def direct(n):
    def endpoint(late):
        p,q,bias = law(len(n),late)
        l = sum(x/m for x,m in zip(p,n,strict=True))
        k = sum(y/m for y,m in zip(q,n,strict=True))-bias
        return l-k if 2*k<=l else l*l/(4*k)
    return max(endpoint(False),endpoint(True))


def feasible(depth,cut,budget,limit):
    # Expected risks under any stated distribution of adverse worlds
    # lower-bound the worst risk at every profile. Keep common denominators.
    weights = [Q(0)]*depth
    offset = total = Q(0)
    for w,s,late in cut:
        a,t = Q(w),Q(s)
        check(type(late) is bool and a>0 and 0<=t<=1,"law")
        p,q,bias = law(depth,late)
        for i in range(depth):
            weights[i] += a*t*(p[i]-t*q[i])
        offset += a*t*t*bias
        total += a
    check(total==1,"mixture")
    L = lcm(*[x.denominator for x in weights])*lcm(*range(1,budget+1))
    cap = ((limit-offset)*L).__floor__()
    cost = [[None]+[int(x*L)//k for k in range(1,budget+1)] for x in weights]

    @lru_cache(maxsize=None)
    def least(i,b,top):
        if i==depth:
            return 0
        stop = min(b-depth+i+1,top)
        return min(cost[i][x]+least(i+1,b-x,x) for x in range(1,stop+1))

    def walk(n,b,m,left):
        j = len(n)
        if least(j,b,m)>left:
            return
        if j==depth:
            yield n
        else:
            for x in range(1,min(b-depth+j+1,m)+1):
                yield from walk(n+(x,),b-x,x,left-cost[j][x])

    kept = list(walk((),budget,budget,cap))
    least.cache_clear()
    return kept


def count(b):
    v = [1]+[0]*b
    for a in range(1,b+1):
        for i in range(a,b+1):
            v[i] += v[i-a]
    return sum(v[1:])


def verify(doc,verbose=False):
    b = doc["budget"]
    cuts = doc["cuts"]
    n,r = tuple(doc["profile"]),Q(doc["risk"])
    check(b==128 and 1<=len(cuts)<=b,"budget/depth")
    check(sum(n)<=b and min(n)>0 and n==tuple(sorted(n,reverse=True)),"schedule")
    check(direct(n)==r,"incumbent risk")
    winners = []
    seen = 0
    for j,cut in enumerate(cuts,1):
        possible = feasible(j,cut,b,r)
        if j==len(cuts)<b:
            check(not possible and all(not late for _,_,late in cut),"deep schedules")
        for profile in possible:
            actual = direct(profile)
            check(actual>=r,"improvement found")
            if actual==r:
                winners.append(profile)
        seen += len(possible)
        if verbose:
            print(f"Depth {j:2d} has {len(possible)} candidates after the exact bound")
    check(winners==[n],"no unique optimizer")
    return count(b),seen,n,r


if __name__=="__main__":
    f = Path(__file__).resolve().parents[1]/"results"/"visit_grid"/"optimum.json"
    profiles,tested,winner,risk = verify(json.loads(f.read_text()),True)
    print(f"{profiles} feasible profiles, {tested} explicit risk comparisons")
    print("Verified the unique optimizer",winner,"with raw risk",risk)
