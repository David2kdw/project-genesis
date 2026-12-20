"""I3. Upper support over arbitrary binomial mixtures. No optimization here.

Inputs are finite decimal parameters, histograms and positive tangent vectors.
Their provenance or optimality is not needed to check the inequalities.
"""
from __future__ import annotations

import csv
from collections import defaultdict
from functools import lru_cache
from math import comb

from .common import table
from .field_fit import OUT, read_data
from .provision_proof import Box, SCALE, ceil, num
from .zero_resolution import cells
from .zero_visits import decay, log_box


def records(name):
    with (OUT/name).open(encoding="utf8") as f:
        yield from csv.DictReader(f)


def split_upper(coeff):
    """One de Casteljau split at 1/2, rounding every average up."""
    left, right = [], []
    while coeff:
        left.append(coeff[0])
        right.append(coeff[-1])
        coeff = [(a+b+1)//2 for a,b in zip(coeff,coeff[1:])]
    return left,right[::-1]


def maximum(coeff, max_depth=22, tolerance=SCALE//10**10):
    """An upper bound even when reaching max_depth before tolerance."""
    threshold = max(coeff[0], coeff[-1])
    best, leaves = threshold, 0
    todo = [(list(coeff),0)]
    while todo:
        row,depth = todo.pop()
        sup = max(row)
        if depth == max_depth or sup <= threshold+tolerance:
            best = max(best,sup)
            leaves += 1
        else:
            left,right = split_upper(row)
            threshold = max(threshold,left[-1])
            # The next branch with larger coefficient bound is visited first.
            todo.extend((r,depth+1) for r in sorted([left,right],key=max))
    return best, leaves


def tangent(y, center):
    if len(center) != len(y) or any(z.lo <= 0 for z in center):
        raise ValueError("reference")
    value = sum(log_box(z)*int(h) for h,z in zip(y,center))
    polynomial = [(num(int(h))/z).hi for h,z in zip(y,center)]
    top, leaves = maximum(polynomial)
    # For any mixture p, log L(p) <= log L(center) - n + int Phi dG.
    extra = top - int(sum(y))*SCALE
    return value.hi+extra, extra, leaves


@lru_cache(maxsize=2500)
def conditional_void(a,b,q,m):
    answers = [num(1)]
    power = num(1)
    for k in range(1,m+1):
        power *= 1-q
        z = a*k+b*(1-power)
        # z < 32 for the stipulated computational box.
        root = decay(z/2)
        answers.append(root*root)
    return answers


def evaluate(y, candidate):
    psi,a,b,q = [num(candidate[k]) for k in ("psi","a","b","q")]
    if min(psi.lo,a.lo,b.lo,q.lo) <= 0 or psi.hi>SCALE or q.hi>=SCALE:
        raise ValueError("parameters outside the model")
    m = len(y)-1
    void = [1-psi+psi*z for z in conditional_void(a,b,q,m)]
    p = list(cells(void,m))
    total = sum(p)
    if not total.lo <= SCALE <= total.hi:
        raise ArithmeticError("mass")
    ans = sum(log_box(z)*int(h) for h,z in zip(y,p) if h)
    if ans.hi-ans.lo >= SCALE//10**60:
        raise ArithmeticError("precision")
    return ans


def rows():
    unit = 10**10
    hist = read_data()
    refs = defaultdict(list)
    for r in records("tangents.csv"):
        if int(r["k"]) != len(refs[r["name"]]):
            raise ValueError("missorted reference")
        refs[r["name"]].append(num(r["reference"]))
    checks = {}
    for k,y in hist.items():
        checks[k] = tangent(y,refs[k])
        print("envelope",k,checks[k][0]/SCALE,checks[k][1]/SCALE,checks[k][2],flush=True)
    for source, filename in (("free","candidates.csv"),("grid","profiles.csv")):
        for z in records(filename):
            k = z["name"]
            top, extra, leaves = checks[k]
            score = evaluate(hist[k],z)
            delta = top-score.lo
            if delta < 0:
                raise ArithmeticError("candidate exceeded envelope")
            yield dict(name=k,source=source,psi=z["psi"],logL_lower=score.lo*unit//SCALE,
                       logL_upper=ceil(score.hi*unit,SCALE),
                       envelope=ceil(top*unit,SCALE),slope_excess=ceil(extra*unit,SCALE),
                       leaves=leaves,gap_upper=ceil(delta*unit,SCALE),denominator=unit,
                       within_two=int(delta <= 2*SCALE))


if __name__ == "__main__":
    table(OUT/"gaps.csv",rows())
