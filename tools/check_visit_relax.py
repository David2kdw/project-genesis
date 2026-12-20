"""Rational bounds for the best reciprocal-tail integer schedules (stdlib only).

Uses only profiles.csv and the intervals and proposed fractions from dual.csv.
Ignores all floating-point results in the search tables. Run from project root.
"""
import argparse
import csv
from collections import defaultdict
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

OUT = Path(__file__).resolve().parents[1]/"results"/"visit_grid"
PRECISION = 10**16


def check(test):
    if not test:
        raise ArithmeticError("bound check")


def lower(budget,start,end,p,late):
    # Through end there are no more hits after start. The remaining
    # conditional mass c can first report at end+1.
    check(0<=p<=1 and 1<=start<=end<=budget)
    c = Q(int(late),end+1)

    # Rational lower convex hull, as a stack of (index,value) vertices.
    pts = []
    for j in range(1,start+2):
        f = p*(Q(1,j)-c) if j<=start else Q(0)
        v = f*(1-f)
        while len(pts)>=2:
            (x,a),(y,d) = pts[-2:]
            if (a-d)*(j-y)>=(d-v)*(y-x):
                break
            pts.pop()
        pts.append((j,v))

    # Round each square root down by integer arithmetic.
    roots = []
    for (x,a),(y,d) in zip(pts,pts[1:]):
        drop = (a-d)/(y-x)
        r = isqrt(drop.numerator*PRECISION**2//drop.denominator)
        roots.extend([r]*(y-x))
    check(len(roots)==start and all(a>=d>=0 for a,d in zip(roots,roots[1:])))

    # The final numbers fixed at one need no further budget.
    total = sum(roots)
    k = start
    used = budget
    fixed = 0
    while k>0 and roots[k-1]*used<=total:
        k -= 1
        total -= roots[k]
        fixed += roots[k]**2
        used -= 1
    if k:
        check(used>0 and roots[k-1]*used>=total)
    term = Q(total**2,used) if k else Q(0)
    return (p*c)**2+(fixed+term)/PRECISION**2


def upper(counts):
    # Direct evaluation of (1) for reciprocal silence at each endpoint.
    def value(c):
        linear,quad,weight = Q(0),c*c,Q(0)
        for i,n in enumerate(counts,1):
            q = Q(1,i)-c
            step = Q(1,n)-weight
            check(step>=0)
            linear += step*q
            quad -= step*q*q
            weight += step
        if quad<0 and -linear/(2*quad)<1:
            return -linear*linear/(4*quad)
        return linear+quad
    return max(value(Q(0)),value(Q(1,len(counts)+1)))


def round_out(x,up):
    scaled = x*PRECISION
    value = -(-scaled).__floor__() if up else scaled.__floor__()
    return f"{value//PRECISION}.{value%PRECISION:016d}"


def verify():
    groups,designs = defaultdict(list),defaultdict(list)
    with (OUT/"dual.csv").open() as f:
        for row in csv.DictReader(f):
            groups[int(row["budget"])].append(row)
    with (OUT/"profiles.csv").open() as f:
        for row in csv.DictReader(f):
            n = designs[int(row["budget"])]
            check(int(row["j"])==len(n)+1)
            n.append(int(row["fields"]))
    check(groups.keys()==designs.keys() and len(groups)>0)
    for b,rows in groups.items():
        n = designs[b]
        check(n and min(n)>0 and sum(n)<=b)
        u = upper(n)
        start = 1
        lbs = []
        for x in rows:
            check(start==int(x["from_depth"]))
            end = int(x["to_depth"])
            lbs.append(lower(b,start,end,Q(x["fraction"]),Q(x["c"])!=0))
            start = end+1
        check(start==b+1)
        lb = min(lbs)
        check(0<lb<=u)
        yield dict(budget=b,depth=len(n),intervals=len(lbs),lower=round_out(lb,False),
                   upper=round_out(u,True),relative_gap_upper=round_out(u/lb-1,True))


def main(write):
    values = list(verify())
    for r in values:
        print(r["budget"],r["lower"],r["upper"],r["relative_gap_upper"])
    path = OUT/"verified.csv"
    if write:
        with path.open("w",newline="") as f:
            w = csv.DictWriter(f,fieldnames=values[0],lineterminator="\n")
            w.writeheader()
            w.writerows(values)
    else:
        with path.open() as f:
            check(list(csv.DictReader(f))==[{k:str(x) for k,x in r.items()} for r in values])


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write",action="store_true")
    main(parser.parse_args().write)
