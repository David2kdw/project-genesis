"""D2b. Locate switches and check their signs using exact-integer enclosures."""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod, sqrt, erfc

from scipy.optimize import brentq

from .ages import OUT
from .common import table
from .gaussian_bounds import compare, S
from .pentagon import exact, parabola


def laws(ages,probs,rule):
    """Apply the two-route variance parabola separately to every time layer."""
    shared = {F(3,20)+2*t:p for t,p in zip(ages,probs,strict=True)}
    dispersed = defaultdict(F)
    rows = [(0,F(0))]+list(zip(ages,probs))
    for sample in product(rows[1:],repeat=5):
        a,b,c = parabola([0]*5,F(1,8))
        for (lo,_),(hi,_) in zip(rows[:-1],rows[1:]):
            if lo==hi:
                continue
            u,v,w = parabola([int(t>=hi) for t,p in sample],F(0))
            a,b,c = a+(hi-lo)*u,b+(hi-lo)*v,c+(hi-lo)*w
        x = b/a if rule=="known" else F(2,5)
        dispersed[c-x*(2*b-a*x)] += prod(p for _,p in sample)
    if len(ages)==2:
        check = defaultdict(F)
        for row in exact():
            check[row[rule]] += F(1,32)
        assert check==dispersed
    return shared,dispersed


def difference(w,shared,dispersed):
    def fail(law):
        return sum(float(p)*erfc(w/sqrt(2*float(v))) for v,p in law.items())
    return fail(shared)-fail(dispersed)


def certified(label,rule,law,w,expected):
    bounds = compare(w,*law)
    if min(expected*bounds["lo"],expected*bounds["hi"]) <= 0:
        raise ArithmeticError((label,rule,w,expected,bounds))
    return dict(design=label,reader=rule,width=float(w),exact=w,sign=expected,
                difference=(bounds["lo"]+bounds["hi"])/(2*S),
                shared_miss=(bounds["miss_lo"]+bounds["miss_hi"])/(2*S),
                **{k:str(v) for k,v in bounds.items()})


def switches():
    # Floating-point roots only guide the subsequent exact integer checks.
    scale = 10**9
    for rule in ("fixed","known"):
        law = laws((0,1),(F(1,2),F(1,2)),rule)
        for left,right,direction in ((.1,2,1),(2.,22.,-1)):
            r = brentq(difference,left,right,args=law,xtol=1.e-13)
            t = int(scale*r)
            for x,sign in [(t,-direction),(t+1,direction)]:
                yield certified("binary",rule,law,F(x,scale),sign)
    # A selected, independently evaluated three-age example.
    law = laws((0,1,100),(F(499,1000),F(499,1000),F(1,500)),"fixed")
    for w,sign in ((1,-1),(2,1),(5,-1),(20,1),(240,-1)):
        yield certified("three", "fixed", law, F(w),sign)
    # For the age-aware reader the final negative tail follows by comparison
    # of the two maximum variances. The first four finite signs are enclosed.
    q = F(1,10**40)
    law = laws((0,1,100),((1-q)/2,(1-q)/2,q),"known")
    assert max(law[1])>max(law[0])
    for w,sign in ((1,-1),(2,1),(19,-1),(35,1)):
        yield certified("three", "known", law, F(w),sign)


if __name__=="__main__":
    data = list(switches())
    for d in data:
        print(*list(d.values())[:7])
    table(OUT/"switches.csv",data)
