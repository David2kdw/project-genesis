"""C4i. Check the phase approximation at, above and below threshold."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal as D,localcontext
import math

from genesis.treezero import decimal_search
from .common import table
from .treezero import OUT,ALPHA,verify,parameters


def phase_root(b,star,rho,m,A,B,delta,shift):
    """Approximation by a subsequential limit. This is not an enclosure."""
    q = ALPHA
    d = q*rho/(1-rho)
    qp = rho*(q-1)/(star*(1-rho))
    start = m/(m-1)*(-A*delta).exp()
    scale = (-B*delta).exp()
    j = math.ceil(84/float(A))
    k = math.ceil(84/float(B))
    growth = m**j
    decay = rho**k

    def score(t):
        # E exp(-x W) with x=t*start, approximated by iteration at
        # 1-x/m^j, followed by k more iterates for S.
        x = 1-t*start/growth
        for _ in range(j+k):
            x = (1-star+star*x)**b
        return scale*(x-q)/decay+shift*qp-d*t
    lo,hi = D(0),D(100)
    if score(hi)>=0:
        raise ArithmeticError("upper bracket too small")
    for _ in range(95):
        mid = (lo+hi)/2
        if score(mid)>0:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def example(job):
    b,n,k = job
    digits = 80+math.ceil(n*math.log10(b))
    t = 10**digits
    with localcontext() as ctx:
        ctx.prec = digits
        z = ALPHA**(D(1)/b)
        star = (1-z)/(1-ALPHA)
        m = star*b
        rho = m*z**(b-1)
        A,B = m.ln(),-rho.ln()
        cnt = n*B/(A+B)
        delta = cnt-int(cnt)
        scale = (cnt*A).exp()
        weight = D(k)/100
        shift = format(weight/scale,".24E") if k else "0"
        a,h = parameters("matched",b,t,shift)
        p = D(a+h)/(2*t)
        low,high = decimal_search(b,n,p,ALPHA)
        verify(dict(case="matched",b=b,depth=n,shift=shift,precision=digits,lower=low,upper=high))
        finite = scale*(D(low)+D(high))/2
        limit = phase_root(b,star,rho,m,A,B,delta,weight)
        return dict(b=b,depth=n,weight=weight,shift=shift,lower=low,upper=high,
                    phase=float(delta),scaled=format(finite,".15f"),predicted=format(limit,".15f"),
                    relative=float((finite-limit)/limit))


def controls():
    rows = []
    with localcontext() as ctx:
        ctx.prec = 170
        for n in (30,31,32,60,61,62,120,121,122,180,181,182):
            m = 1+D(2).sqrt()
            q = m**(-4)
            factor = (m.ln()*2*n/3).exp()
            low,high = decimal_search(4,n,m/4,q,16)
            t = (D(low)+D(high))/2*factor
            rows.append(dict(offspring="binomial4",n=n,residue=n%3,scaled=format(t,".16f")))
            m = D(4)
            factor = (m.ln()*n/2).exp()
            lo,hi = D(0),D(10)
            for _ in range(85):
                t = (lo+hi)/2
                y = 1-t/factor
                s = 1
                for _ in range(n):
                    s = 1/(1+m*(1-y*s))
                if s>1/m:
                    lo = t
                else:
                    hi = t
            rows.append(dict(offspring="geometric",n=n,residue=n%2,scaled=format((lo+hi)/2,".16f")))
    table(OUT/"controls.csv",rows)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    jobs = [(b,n,k) for b in (2,3,8) for k in (-1,0,1) for n in (32,64,128,256,512)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        table(OUT/"phase.csv",pool.map(example,jobs))
    controls()
