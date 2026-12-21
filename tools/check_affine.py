#!/usr/bin/env python3
"""Independent I4m certificates. No project or third-party imports.

Run with python -S. See docs/theory/affine-visits.md for the inequalities.
All grid bounds and distances round out. Search tolerances play no role.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from decimal import Decimal, localcontext, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as Q
from io import StringIO
import json
from math import comb, isqrt
from pathlib import Path

OUT = Path(__file__).resolve().parents[1]/"results"/"visit_equal"
BITS = 768
ONE = 1<<BITS
UNITS = 10**36
RATIO = 8


def require(value):
    if not value:
        raise ValueError("invalid certificate or domain")


def dec(x,up=False):
    with localcontext() as c:
        c.prec = 16
        c.rounding = ROUND_CEILING if up else ROUND_FLOOR
        return str(Decimal(x.numerator)/Decimal(x.denominator))


def power_floor(num,den,n):
    """Lower dyadic approximation to (num/den)**n for 0<=num<=den.

    Each leaf or internal multiplication loses less than 1 ulp. The full
    multiplication tree has n leaves, whether repeated factors are cached
    or not. Error is at most 2*n ulps as all factors are between 0 and 1.
    """
    if not n:
        return ONE
    a = (num<<BITS)//den
    total = ONE
    while n>1:
        if n%2:
            total = (total*a)>>BITS
        a = (a*a)>>BITS
        n >>= 1
    return (total*a)>>BITS


def affinity(m,witness,D,mass):
    """Round the full alphabet's affinity down. Discard terms above 128.

    For m<=128 compute exact count numerators, even for u very close to
    one. For larger m round p0 and each recursion down on a dyadic grid.
    """
    end = min(m,128)
    x,y = [0]*(end+1),[0]*(end+1)
    den = D**m if m<=128 else ONE
    for u,l,r in witness:
        v = D-u
        if not v:
            if end==m:
                x[m]+=l*den
                y[m]+=r*den
            continue
        z = v**m if m<=128 else power_floor(v,D,m)
        for j in range(end+1):
            if not z:
                break
            x[j]+=l*z
            y[j]+=r*z
            z = z*(m-j)*u//((j+1)*v)
    return Q(sum(isqrt(a*b) for a,b in zip(x,y)),den*mass)


def lower(cell,D,mass):
    m,n,e = cell["visits"],cell["fields"],Q(cell["floor"])
    w = cell["pair"]
    require(all(type(x)==int and x>=0 for row in w for x in row))
    require(all(u==0 or e*D<=u<=D for u,l,r in w))
    require(sum(l for u,l,r in w)==mass==sum(r for u,l,r in w))
    gap = Q(abs(sum(l-r for u,l,r in w if u==0)),mass)
    A = affinity(m,w,D,mass)
    require(0<=A<=1)
    joint = Q(power_floor(A.numerator,A.denominator,2*n),ONE)
    value = gap**2/4*joint
    r = isqrt(n)+int(isqrt(n)**2<n)
    return gap, A, value, max(value,Q(1,4*(r+1)**2))


def setup(m,a,g):
    t = g[-1]
    c = [comb(m,j) for j in range(len(g)-1)]
    x = [w*(p-t) for w,p in zip(c,g)]
    y = [w*(p*p-t*t) for w,p in zip(c,g)]
    return a+t,t*t,x,y,m-len(x)+1


def point(r,s,data,n,H):
    """Round up Q(r/s) on the positive support in units of 1/UNITS."""
    a,b,x,y,k = data
    v = s-r
    U,V = x[0],y[0]
    u = 1
    for j in range(1,len(x)):
        u *= r
        U = U*v+x[j]*u
        V = V*v+y[j]*u
    base = (s**(len(x)-1))<<BITS
    z = power_floor(v,s,k)
    w = min(ONE,z+2*k)
    peak = max(abs(a*base+U*z),abs(a*base+U*w))
    second = b*base+V*(w if V>=0 else z)
    num = n*peak*peak+second*base
    den = n*(base*H)**2
    return -((-num*UNITS)//den)


def upper(cell,H):
    m,n,e = cell["visits"],cell["fields"],Q(cell["floor"])
    a,g = cell["intercept"],cell["score"]
    require(type(a)==int and all(type(v)==int for v in g))
    require(2<=len(g)<=m+1)
    data = setup(m,a,g)
    maximum = 0
    # theta=2 atan(i/N) and its reflection about pi/2. The half
    # angular mesh is at most 1/N, with cosines known rationally.
    N = RATIO*m
    d,b = e.denominator,e.numerator
    for i in range(N+1):
        z = i*i+N*N
        for h in (i*i,N*N):
            u,v = b*z+(d-b)*h,d*z
            maximum = max(maximum,point(u,v,data,n,H))
    # Isolated atom and positive support are certified separately.
    atom = Q(n*(H-a-g[0])**2+g[0]**2,n*H**2)
    grid = Q(maximum,UNITS)
    return atom,grid,max(atom,grid*Q(N*N,N*N-m*m))


def verify(params):
    cell,D,mass,H = params
    m,n,e = cell["visits"],cell["fields"],Q(cell["floor"])
    require(all(type(v)==int and v>0 for v in (m,n,D,mass,H)))
    require(0<e<1)
    gap,A,pair,lo = lower(cell,D,mass)
    atom,grid,hi = upper(cell,H)
    hi = min(hi,Q(1,4))
    require(0<lo<=hi)
    return dict(visits=m,fields=n,floor=str(e),gap=dec(gap),
                affinity=dec(A),pair=dec(pair),atom=dec(atom,True),
                mesh=dec(grid,True),lower=dec(lo),upper=dec(hi,True),
                ratio=dec(hi/lo,True))


def main(workers,write):
    data = json.loads((OUT/"witnesses.json").read_text())
    params = [(p,data["scale"],data["mass"],data["score"]) for p in data["cells"]]
    require([(p["visits"],p["fields"],p["floor"]) for p,*_ in params]==[
        (2**j,n,str(Q(1,d))) for d in (100,1000,10000) for j in range(2,13)
        for n in (100,10000,1000000,10000000000)])
    rows = []
    with ProcessPoolExecutor(workers) as pool:
        for i,q in enumerate(pool.map(verify,params),1):
            rows.append(q)
            if i%4==0:
                print(i,len(params),q["floor"],q["visits"],q["ratio"],flush=True)
    out = StringIO()
    writer = csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    path = OUT/"certified.csv"
    if write:
        path.write_text(out.getvalue(),encoding="utf8")
    else:
        require(path.read_text(encoding="utf8")==out.getvalue())
    print("Verified",len(rows),"maximum ratio",max(Decimal(v["ratio"]) for v in rows))


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    main(args.workers,args.write)
