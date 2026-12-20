"""I4h common-class comparison using exact arithmetic, without search libraries."""
import argparse
from collections import defaultdict
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

T = 10**28
OUT = Path(__file__).resolve().parents[1]/"results"/"visit_grid"


def check(x):
    if not x:
        raise ArithmeticError("crossover audit failed")


def ceil(a,b):
    return -((-a)//b)


def lower(b,L,R,p):
    """Any reach counts ending at j in [L,R], iid uniform eligible U."""
    check(0<=p<=1 and 1<=L<=R<=b)
    num,den = p.numerator,p.denominator
    def variance(i,k):
        a,d = num*(k+1-i),den*(k+1)*i
        return (a*(d-a)*T)//(d*d)

    # Coordinatewise lower bounds on V_i=F_i(1-F_i), rounded down.
    pts = []
    for i in range(1,L+2):
        q = variance(i,L)
        if i==1:
            q = min(q,variance(i,R))
        while len(pts)>1:
            (x,a),(y,d) = pts[-2:]
            if (a-d)*(i-y)>=(d-q)*(y-x):
                break
            pts.pop()
        pts.append((i,q))

    # The convex minorant gives a lower bound because inverse reach counts
    # are nondecreasing. Round the square root of each drop downward.
    z = []
    for (i,u),(j,v) in zip(pts,pts[1:]):
        z.extend([isqrt((u-v)*T//(j-i))]*(j-i))
    check(len(z)==L and all(x>=y>=0 for x,y in zip(z,z[1:])))
    total,flat,left = sum(z),0,b
    while z and z[-1]*left<=total:
        x = z.pop()
        flat += x*x
        total -= x
        left -= 1
    val = Q(total*total,left) if z else Q(0)
    return (p/(R+1))**2+(flat+val)/T**2


def maximize(linear,quad):
    if 2*quad+linear>=0:
        return linear+quad
    return -linear*linear/(4*quad)


def upper(n):
    """All temporal first-hit records under H_j=1/(1+j)."""
    m = len(n)
    def endpoint(late):
        c = Q(int(late),m+1)
        a = d = 0
        for i,k in enumerate(n,1):
            # Round the linear term up, and the subtracted quadratic down.
            x,y = (1,k) if i==1 else (n[i-2]-k,n[i-2]*k)
            z = c.denominator-i*c.numerator
            w = i*c.denominator
            a += ceil(T*x*z,y*w)
            d += T*x*z*z//(y*w*w)
        return maximize(Q(a,T),c*c-Q(d,T))
    return max(endpoint(False),endpoint(True))


def optimum_cap(n):
    # Uniform eligibility, pi=1. Difference between M and M+1 has
    # the sign of (2M-1)(M+1)(M+2) - (n-1)(2M+3).
    def bigger(m):
        return (2*m-1)*(m+1)*(m+2)>=(n-1)*(2*m+3)
    m = max(2,isqrt(n))
    while not bigger(m):
        m += 1
    while m>2 and bigger(m-1):
        m -= 1
    return m


def return_bracket(b):
    """Lower for any cap and upper at one cap, stationary envelope."""
    n = b//2
    m = optimum_cap(n)
    check(2<=m<=b)
    h = [0]
    for i in range(1,m+1):
        h.append(h[-1]+T//i)
    c = Q(1,m+1)
    q = 2*Q(h[m],T)-1-(2*m-1)*c
    lo = min(c*c+(q-(1-c)**2)/n,Q(1,4)+Q(1,4*b))
    # c=0 has last retained vertex at floor(m/2); interior break
    # c_i=(2i-m)/(i(i+1)); c=1/(m+1) uses all vertices.
    hi = Q(0)
    for i in range(m//2,m+1):
        if i==m:
            c = Q(1,m+1)
            q = 2*Q(h[m]+m,T)-1-(2*m-1)*c
        else:
            c = Q(max(0,2*i-m),i*(i+1))
            q = 2*Q(h[i]+i,T)-1+Q(m-i+1,i+1)-(m+i)*c
        hi = max(hi,maximize(q/n,c*c-(1-c)**2/n))
    return lo,hi,m


def fmt(x,up):
    value = (ceil if up else int.__floordiv__)(10**19*x.numerator,x.denominator)
    return f"{value//10**19}.{value%10**19:019d}"


def verify(verbose=False):
    groups,profiles = defaultdict(list),defaultdict(list)
    with (OUT/"wide_witnesses.csv").open() as f:
        for row in csv.DictReader(f):
            groups[int(row["budget"])].append(row)
    with (OUT/"wide_decisions.csv").open() as f:
        for row in csv.DictReader(f):
            n = profiles[int(row["budget"])]
            check(int(row["date"])==len(n)+1)
            n.append(int(row["reach"]))
    check(set(groups)==set(profiles)=={2**i for i in range(7,33)})
    for b,rows in groups.items():
        n = profiles[b]
        check(n and n[-1]>=1 and sum(n)<=b and all(x>=y for x,y in zip(n,n[1:])))
        j = 1
        hi = upper(n)
        lows = []
        for r in rows:
            check(j==int(r["lo"]))
            endpoint = int(r["hi"])
            lows.append(lower(b,j,endpoint,Q(r["pi"])))
            j = endpoint+1
        check(j==b+1)
        lo = min(lows)
        a,d,m = return_bracket(b)
        check(0<lo<=hi and 0<a<=d)
        result = "first" if hi<a else "second" if d<lo else "unresolved"
        if verbose:
            print(b,result,fmt(lo,False),fmt(hi,True),fmt(a,False),fmt(d,True),flush=True)
        yield dict(budget=b,intervals=len(rows),first_depth=len(n),return_cap=m,
                   first_lower=fmt(lo,False),first_upper=fmt(hi,True),
                   return_lower=fmt(a,False),return_upper=fmt(d,True),smaller=result)


def main(write):
    values = list(verify(True))
    path = OUT/"crossover.csv"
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
