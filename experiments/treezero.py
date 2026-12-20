"""C4h. Invert the tree recurrence with independently verifiable brackets."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from decimal import Decimal as D,localcontext
from fractions import Fraction
from functools import lru_cache
import math
from pathlib import Path

from genesis.treezero import decimal_search,fixed_point_null_bound
from .common import table


OUT = Path("results/treezero")
CASES = ("sparse","growth","trapped","interior","threshold","rounded4","high",
         "below_slow","above_slow","below_fast","above_fast")
DEPTHS = (1,2,4,8,16,32,64,128,256,512)
ALPHA = D(".05")


@lru_cache(maxsize=None)
def root_floor(x,b):
    """floor(x**(1/b)), nonnegative integers. Verify the integer certificate."""
    if x<0 or b<1:
        raise ValueError("nonnegative radicand and positive degree needed")
    if x==0:
        return 0
    u = 1<<((x.bit_length()+b-1)//b)
    while True:
        w = ((b-1)*u+x//u**(b-1))//b
        if w>=u:
            if not u**b<=x<(u+1)**b:
                raise ArithmeticError("bad integral root")
            return u
        u = w


def parameters(case,b,unit,shift):
    """Outward integer enclosure of p. 20*alpha=1."""
    q = root_floor(unit**b//20,b)
    left = Fraction(unit-1-q,unit)
    right = Fraction(unit-q,unit)
    def transform(r):
        star = r*20/19
        if case=="sparse":
            return Fraction(1,2*b)
        if case=="growth":
            return Fraction(1,b)
        if case=="trapped":
            return (r+Fraction(1,b))/2
        if case=="interior":
            return (r+star)/2
        if case=="threshold":
            return star
        if case=="rounded4":
            return round(star,4)
        if case=="high":
            return (star+1)/2
        if case not in CASES and case!="matched":
            raise ValueError(case)
        return star+Fraction(shift)
    return math.floor(unit*transform(left)), math.ceil(unit*transform(right))


def verify(row):
    """Check every endpoint in base-10 integers without a decimal recurrence."""
    case = row["case"]
    b,n = int(row["b"]),int(row["depth"])
    t = 10**int(row["precision"])
    p,q = parameters(case,b,t,row["shift"])
    l,h = (Fraction(row[k])*t for k in ("lower","upper"))
    if not (0<=p<=q<=t and 0<l<=h<=t and l.denominator==1
            and h.denominator==1 and 10**13*(h-l)<=l):
        raise ValueError("invalid enclosure")
    # The null decreases with both f and p.
    if fixed_point_null_bound(b,q,int(l),n,t,False)*20<t:
        raise ArithmeticError(f"failed lower endpoint: {row}")
    if h<t and fixed_point_null_bound(b,p,int(h),n,t,True)*20>t:
        raise ArithmeticError(f"failed upper endpoint: {row}")


def solve(job):
    b,n,case = job
    digits = 80+math.ceil(n*math.log10(b))
    t = 10**digits
    with localcontext() as ctx:
        ctx.prec = digits
        r = ALPHA**(D(1)/b)
        star = (1-r)/(1-ALPHA)
        A,B = (b*star).ln(),-(b*star*r**(b-1)).ln()
        c = A*B/(A+B)
        perturbed = case.startswith(("below","above"))
        shift = "0"
        if perturbed:
            eta = c/2 if case.endswith("slow") else c*2
            sign = "-" if case.startswith("below") else ""
            shift = sign+format((-eta*n).exp()/100,".24E")
        p,q = parameters(case,b,t,shift)
        m = D(p+q)/(2*t)
        low,high = decimal_search(b,n,m,ALPHA)
        row = dict(case=case,b=b,depth=n,shift=shift,precision=digits,lower=low,upper=high)
        verify(row)
        pred = D(0)
        if case=="threshold" or case.endswith("fast"):
            pred = c
        elif case=="below_slow":
            pred = c/2
        elif case=="above_slow":
            pred = A*(1-c/(2*B))
        elif m>star:
            pred = (b*m).ln()
        mean = D(0)
        for _ in range(n):
            mean = b*m*(mean+1)
        u = (D(low)+D(high))/2
        u_inf = min(D(1),max(D(0),((1-r)-m*(1-ALPHA))/(m*ALPHA)))
        if case=="threshold":
            u_inf = D(0)
        priv_hi = min(D(1),-ALPHA.ln()/mean)
        priv_lo = 1-(ALPHA.ln()/mean).exp()
        return row,dict(case=case,b=b,depth=n,p=float(m),predicted=float(pred),
                        log10_mean=float(mean.log10()),log10_U=float(u.log10()),
                        neg_log_per_depth=float(-u.ln()/n),scaled=float(u*(pred*n).exp()),
                        U_fixed_p=format(u_inf,".10E") if u_inf else "0",
                        ratio_fixed_p=format(u/u_inf,".10E") if u_inf else "",
                        private_log10_lo=float(priv_lo.log10()),private_log10_hi=float(priv_hi.log10()))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--check",action="store_true",help="only recheck existing brackets")
    args = parser.parse_args()
    jobs = [(b,n,c) for b in (2,3,8) for c in CASES for n in DEPTHS]
    if args.check:
        with (OUT/"brackets.csv").open(encoding="utf8") as f:
            rows = list(csv.DictReader(f))
        if jobs!=[(int(r["b"]),int(r["depth"]),r["case"]) for r in rows]:
            raise ValueError("grid mismatch")
        for r in rows:
            verify(r)
        print(f"verified {len(rows)} integer brackets")
        return
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        brackets,data = zip(*pool.map(solve,jobs))
    table(OUT/"brackets.csv",brackets)
    table(OUT/"rates.csv",data)


if __name__=="__main__":
    main()
