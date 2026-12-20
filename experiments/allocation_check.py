"""Check D1g using closed covariance formulas at 160 decimal digits."""
import csv
from itertools import combinations
from pathlib import Path

import mpmath as mp

OUT = Path("results/linkage")


def check():
    # rho can be within 10^-119 of one at the deepest adjacent comparison.
    with mp.workdps(160), (OUT/"allocations.csv").open(encoding="utf8") as f:
        V,R = {},{1:mp.mpf(1)}
        for t in range(1,101):
            V[t] = (1+2*mp.power(4,1-t))/3
            R[t+1] = R[t]*(4**t-1)/(4**t+2)
        scores = {}
        for s,t in combinations(range(1,101),2):
            ratio = mp.sqrt(V[s]/V[t])
            a,b = [2*mp.asin(ratio*k)/mp.pi for k in (mp.power(2,s-t),R[t]/R[s])]
            scores[s,t] = (a,b,(b-a)/(1+2*a))
        checked = 0
        for r in csv.DictReader(f):
            low = mp.mpf(r["low"])
            t = int(r["horizon"])
            candidates = []
            for pair,(a,b,c) in scores.items():
                if pair[1]>t:
                    continue
                candidates.append((low*b-a,pair,mp.mpf(0)))
                if r["mode"]=="shared":
                    candidates.append((low*c,pair,2*a/(1+2*a)))
            gap,key,w = max(candidates)
            if gap<=0:
                if r["total"]!="":
                    raise ArithmeticError(r)
            else:
                if key!=(int(r["s"]),int(r["t"])):
                    raise ArithmeticError((key,r))
                if abs((low-gap)/mp.mpf(r["shortfall"])-1)>mp.mpf("1e-8"):
                    raise ArithmeticError(r)
                target = 8*mp.log(10)/gap**2
                if (mp.ceil(w*target)!=int(r["count_cal"]) or
                        mp.ceil((1-w)*target)!=int(r["count_test"])):
                    raise ArithmeticError(r)
            checked += 1
    if checked!=144:
        raise ValueError("incomplete design grid")
    print(checked,"designs checked with high precision")


if __name__=="__main__":
    check()
