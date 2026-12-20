"""Exact integer probability convolutions for a selected budget of 128 visits."""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction as Q
import json
from math import lcm

from genesis.horizons import plan,power
from .visit_grid import OUT
from .common import table

B = 128
GRID = 16384


def split_risk(laws,g,p):
    """Polynomial product truncated at total g, integers packed in base 2**bits."""
    encoded = []
    mass = 1
    for law in laws:
        den = lcm(*(p.denominator for p in law.values()))
        coeff = {j:int(q*den) for j,q in law.items() if q}
        if sum(coeff.values())!=den or min(coeff)<0 or min(coeff.values())<0:
            raise ArithmeticError("invalid marginal law")
        encoded.append(coeff)
        mass *= den
    # Every intermediate coefficient is <= mass, even before truncation.
    width = (mass.bit_length()+7)//8
    bits = 8*width
    mask = (1<<(g*bits))-1
    poly = 1
    for coeff in encoded:
        poly = sum((poly*value)<<(bits*i) for i,value in coeff.items() if i<g)&mask
    data = memoryview(poly.to_bytes(g*width,"little"))
    under = over = 0
    rest = mass
    for j in range(g):
        c = int.from_bytes(data[j*width:(j+1)*width],"little")
        if c:
            rest -= c
            x = j*p.denominator-g*p.numerator
            if x<0:
                under += x*x*c
            else:
                over += x*x*c
    if rest<0:
        raise ArithmeticError("lost mass")
    over += (g*(p.denominator-p.numerator))**2*rest
    den = mass*(g*p.denominator)**2
    return Q(under,den),Q(over,den)


def first_laws(counts,p,g,up):
    """Conditional U uniform. Positive times have unconditional mass p/(j(j+1))."""
    for i in range(counts[0]):
        law = defaultdict(Q)
        law[0] = Q(1)
        for j,n in enumerate(counts,1):
            if i>=n:
                break
            value = (g+n-1)//n if up else g//n
            a = p/(j*(j+1))
            law[value] += a
            law[0] -= a
        yield law


def first_bounds(counts,p,g=GRID):
    down = split_risk(first_laws(counts,p,g,False),g,p)
    up = down if not any(g%r for r in counts) else split_risk(first_laws(counts,p,g,True),g,p)
    return up[0]+down[1],down[0]+up[1]


def return_value(m,n,p):
    tails = [Q(1)]+[p/(i*(i+1)) for i in range(1,m+1)]+[Q(0)]
    terms = {j:tails[j]-tails[j+1] for j in range(m+1)}
    return sum(split_risk([terms]*n,n,p))


def main():
    a = plan(power(B,1.))
    counts = a.counts.tolist()
    # Under h_m=1/(m+1), m=8 and n=16 the maximum is at pi=3/4.
    # Independently optimize all common depths over the two extreme tails.
    def worst(m):
        n = B//m
        c = Q(1,m+1)
        x,y = c*c-(1-c)**2/n,(1-c)/n
        p = min(Q(1),-y/(2*x)) if x<0 else Q(1)
        return max(Q(1,4*n),(x*p+y)*p)
    equal,m = min((worst(m),m) for m in range(1,B+1))
    if m!=8 or equal!=Q(1,48):
        raise ArithmeticError("equal depth")
    records = []
    exact = []
    for i in range(21):
        p = Q(i,20)
        lower,upper = first_bounds(counts,p)
        r = return_value(a.cap,B//2,p)
        e = first_bounds([16]*8,p,16)
        if e[0]!=e[1] or e[1]>equal or lower>upper:
            raise ArithmeticError("risk bounds")
        exact.append({k:str(x) for k,x in zip(("fraction","equal","nested_lo","nested_hi","return"),
                                              [p,e[0],lower,upper,r],strict=True)})
        records.append(dict(fraction=float(p),equal=float(e[0]),nested_lo=float(lower),
                            nested_hi=float(upper),second=float(r),above_nested=int(lower>equal),
                            above_second=int(r>equal)))
    table(OUT/"certificates.csv",records)
    (OUT/"certificates.json").write_text(json.dumps(dict(B=B,common=[16]*8,common_max=str(equal),
                              reach=counts,denominator=GRID,return_cap=a.cap,rows=exact),
                              indent=2)+"\n")


if __name__=="__main__":
    main()
