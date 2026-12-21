#!/usr/bin/env python3
"""H4k. Check a finite polynomial over the entire physical state-time domain.

Only standard Python integers and exact rationals. Neither the collocation
matrices nor the angular recurrence are required. Read scheduled-check.md.
"""
from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction as Q
from functools import cache
from io import StringIO
import json
from math import factorial, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/"results"/"scheduled"
UNIT = 10**48
DEN = 1 << 106
POLY = 1 << 10


def need(ok):
    if not ok:
        raise ValueError("invalid certificate, constants or domain")


def lower(x):
    return x.numerator*UNIT//x.denominator


def upper(x):
    return -lower(-x)


@dataclass(frozen=True)
class I:
    """Closed fixed-point interval. Endpoints are in 1/UNIT."""
    l: int
    h: int

    def __post_init__(self):
        need(type(self.l)==type(self.h)==int and self.l<=self.h)

    def __neg__(self):
        return I(-self.h,-self.l)

    def __add__(self,b):
        b = exact(b)
        return I(self.l+b.l,self.h+b.h)

    __radd__ = __add__

    def __sub__(self,b):
        return self+-exact(b)

    def __rsub__(self,b):
        return exact(b)+-self

    def __mul__(self,b):
        b = exact(b)
        a = (self.l*b.l,self.l*b.h,self.h*b.l,self.h*b.h)
        return I(min(a)//UNIT,-(-max(a)//UNIT))

    __rmul__ = __mul__

    def __truediv__(self,b):
        b = exact(b)
        need(b.l*b.h>0)
        return self*I(UNIT**2//b.h,-(-UNIT**2//b.l))

    def __rtruediv__(self,b):
        return exact(b)/self

    def __pow__(self,k):
        need(type(k)==int and k>=0)
        return exact(1) if not k else self*(self**(k-1))

    def gap(self,b):
        return max(abs(self.l-b*UNIT),abs(self.h-b*UNIT))/Q(UNIT)

    def enclose(self,r):
        n = upper(r)
        return I(self.l-n,self.h+n)


def exact(x):
    if isinstance(x,I):
        return x
    need(type(x) in (Q,int))
    return I(lower(x),upper(x))


def exp_negative(u):
    """exp(-u), alternating series with u in [0,1.5]."""
    need(0<=u.l<=u.h<=3*UNIT//2)
    s = t = exact(1)
    for k in range(1,45):
        t = -t*u/k
        s = s+t
    return s.enclose(Q(3,2)**45/factorial(45))


def root(lo,k):
    need(lo>=0 and k>=1)
    a,b = 0,1<<((lo.bit_length()+k-1)//k)
    while b-a>1:
        v = (a+b)//2
        if v**k<=lo:
            a = v
        else:
            b = v
    return a


def cbrt(x):
    return I(root(x.l*UNIT**2,3),root(x.h*UNIT**2,3)+1)


def occupancy(z,retry):
    miss = exp_negative(z)
    again = exp_negative(retry*(z-1+miss))
    n = 1-miss*again
    a = retry*miss
    t = 1+retry-a
    return n,(1-n)*t,(1-n)*(a-t**2),(1-n)*(t**3-3*t*a-a),miss,again


def tangency(a,retry):
    """Sign crossing for d/dn [(S^{-1}(n)/n - a)/n]."""
    def diff(z):
        n,s,*_ = occupancy(I(z,z),retry)
        return n-(2*I(z,z)-a*n)*s
    l,h = UNIT//16,UNIT*3//4
    need(diff(l).h<0<diff(h).l)
    for _ in range(115):
        mid = (l+h)//2
        if diff(mid).h<0:
            l = mid
        else:
            need(diff(mid).l>0)
            h = mid
    return I(l,h)


@cache
def physical(family):
    cfg = json.loads((ROOT/"configs"/"parts.json").read_text(),parse_float=Q)
    rule = cfg["rule"]
    g,p,q,w = map(exact,(rule["success"],rule["reset"],Q(1,rule["d"]),rule["setting"]))
    retry = cfg["families"][family]["retry"]
    need(retry in (0,1))
    a = g*(1+p*(q-w))
    need(0<a.l<=a.h<UNIT)
    z = tangency(a,retry)
    n,s,d2,d3,miss,again = occupancy(z,retry)
    B = (z/n-a)/n
    need(0<B.l and B.h<(g*p*(1-q)).l)
    alpha = s*n*n/(1+s*B*n)
    beta = s*B*n
    ell = a+2*B*n
    kappa = -(d2*ell**2+2*s*B)/(2*(1+beta))
    # Variances of the provisional total and of blind seating at fixed load.
    A = a+B*n
    j = q+B*n/(p*g)
    V = n*(A+2*g*g*p*j*(1-w)-A*A)-B*B*n**3*(1-n)
    W = (again*(1-retry*miss))**2*miss*(1-miss-z*miss)+miss*again*(1-again)
    W -= miss**2*retry**2*(z-1+miss)*again**2
    need(min(V.l,W.l,kappa.l)>0)
    L = cbrt((s*s*V+W)/(1+beta)**2/kappa)
    D = 1/(kappa*L)
    c3 = (s*B*(beta-1)+d2*ell*(beta*A-B*n))/(1+beta)**2
    cubic = (d2*ell*B+d3*ell**3/6)/(1+beta)-kappa*c3
    start = (1-cubic/kappa**2)/3
    c = B*n*n/z
    omega = n*(V/n+B*B*n*n*(1-n))/z**2+(1-n/z)/n
    return D, start, c, omega, D*alpha*B/L, n


def schedule(family,variant):
    D,start,c,omega,C,n = physical(family)
    ratio = {"zero":0,"equal":1,"four":4,"fifth":Q(1,5)}[variant]
    b = C*omega*ratio/(2*c)
    r = (2*c*D/ratio) if ratio else exact(0)
    need(b.l>=0 and r.l>=0 and (r.l>0 or b.h==0))
    # For the zero case avoid inflating the radius by multiplying
    # an interval by a spurious reciprocal of zero.
    return b,r,D,start,n


# Power coefficients of P, Q, S, D in cleared equation (5). Low orders first.
P = (1,0,-3,0,2,0,2,0,-3,0,1)
A = (0,-6,-16,16,-32,-12,-16,0,0,2)
S = (4,0,0,0,-8,0,0,0,4)
D = (8,0,24,0,24,0,8)


def derivative(a):
    """Chebyshev coefficients of d/dy, keeping input length."""
    n = len(a)
    out = [0]*(n+1)
    for j in range(n-2,-1,-1):
        out[j] = out[j+2]+2*(j+1)*a[j+1]
    need(out[0]%2==0)
    out[0] //= 2
    return out[:-1]


@cache
def to_basis(p):
    """Power polynomial p to integer Chebyshev coefficients on scale 1024."""
    a = [POLY]
    out = [0]*len(p)
    for j,c in enumerate(p):
        for k,u in enumerate(a):
            out[k] += c*u
        if j<len(p)-1:
            v = [0]*(len(a)+1)
            for k,u in enumerate(a):
                need(u%2==0)
                v[k+1] += u//2
                v[abs(k-1)] += u//2
            a = v
    return tuple((i,u) for i,u in enumerate(out) if u)


def multiply(p,a):
    """Product coefficients on scale 2*POLY relative to a."""
    out = [0]*(len(a)+10)
    for k,u in to_basis(p):
        for i,x in enumerate(a):
            t = u*x
            out[i+k] += t
            out[abs(i-k)] += t
    return out


def norm(a):
    return sum(abs(x) for x in a)


def defect(coeffs,b,r):
    """Uniform bounds on the backward residual and its time derivative."""
    n = len(coeffs[0])
    z = [0]*n
    old = z
    dv = dt = 0
    for j,row in enumerate([*coeffs,z]):
        need(len(row)==n and all(type(x)==int for x in row))
        need(sum(row[::2])==sum(row[1::2]))
        d = derivative(row)
        p,q = multiply(P,derivative(d)),multiply(A,d)
        s = multiply(S,[x-y for x,y in zip(old,d,strict=True)])
        g = multiply(D,[-j*x for x in row])
        if not j:
            for k,v in to_basis(D):
                p[k] += 2*DEN*v
        err = sum(abs((x+y)*UNIT+u*b.l+v*r.l) for x,y,u,v in zip(p,q,s,g,strict=True))
        err += (b.h-b.l)*norm(s)+(r.h-r.l)*norm(g)
        dv += err
        dt += j*r.h*err
        old = d
    # row scales, fixed-point parameter scale, product scale, and D(y)>=8.
    total = DEN*UNIT*2*POLY*8
    return Q(dv,total),Q(dt,total*UNIT)


def clock(coeffs,b,r):
    dv,dt = defect(coeffs,b,r)
    z = Q(isqrt(r.h*UNIT)+1,UNIT)
    tail = 8*dv
    derivative_tail = 8*(dt if not b.h else dt+dv*z*Q(b.h,UNIT))
    values = {}
    for point in ("center","high"):
        f = [sum(row) if point=="high" else sum(row[::4])-sum(row[2::4]) for row in coeffs]
        values[point] = exact(Q(sum(f),DEN)).enclose(tail)
        values[point+"_ds"] = (-r*exact(Q(sum(i*x for i,x in enumerate(f)),DEN))).enclose(derivative_tail)
    return values,dv,dt


def log_reduced(q):
    need(1<=q<=2)
    w = Q(q-1,q+1)
    c = 2*sum(w**j/j for j in range(1,81,2))
    return exact(c).enclose(2*w**81/(81*(1-w*w)))


@cache
def log_k(k):
    i = k.bit_length()-1
    return i*log_reduced(2)+log_reduced(Q(k,1<<i))


def directed(q,up):
    with localcontext() as ctx:
        ctx.prec = 18
        ctx.rounding = ROUND_CEILING if up else ROUND_FLOOR
        return str(Decimal(q.numerator)/Decimal(q.denominator))


def pairs(values):
    out = {}
    for name,a in values.items():
        out[name+"_lo"] = directed(Q(a.l,UNIT),False)
        out[name+"_hi"] = directed(Q(a.h,UNIT),True)
    return out


def check(family,variant,coeffs,forecasts,angular):
    b,r,d,start,n = schedule(family,variant)
    vals,dv,dt = clock(coeffs,b,r)
    vals["center_slope"] = start
    vals["high_slope"] = -start*vals["high_ds"]
    out = dict(family=family,variant=variant,space=len(coeffs[0])-1,time=len(coeffs)-1,
               residual=directed(dv,True),residual_ds=directed(dt,True))
    out.update(pairs(dict(amplitude=b,rate=r,unit=d,**vals)))
    out.update({"angular_"+key:directed(v.gap(Q(angular[key])),True) for key,v in vals.items()})
    for key,v in vals.items():
        need(v.gap(Q(angular[key]))<Q(1,10**7))
    gaps = []
    for a in forecasts:
        q = a["start"]
        m,K = int(a["m"]),int(a["K"])
        need(m**3==K and q in ("high","center"))
        init = (exact(Q(4,5)) if q=="high" else n)*K
        low = n*K/2
        need(init.gap(int(a["initial"]))<Q(1,2))
        need(int(a["cut"])*UNIT<=low.l<=low.h<(int(a["cut"])+1)*UNIT)
        pred = vals[q]*d*m
        corr = vals[q+"_slope"]*log_k(K)
        u,v = pred.gap(Q(a["leading"])),corr.gap(Q(a["log_shift"]))
        gaps.append(dict(id=a["id"],**pairs(dict(leading=pred,shift=corr)),
                         leading_error=directed(u,True),shift_error=directed(v,True)))
        need(u<Q(1,10000) and v<Q(1,10000))
    return out,gaps


def table(path,rows,write):
    stream = StringIO()
    data = csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
    data.writeheader()
    data.writerows(rows)
    if write:
        path.write_text(stream.getvalue())
    else:
        need(path.read_text()==stream.getvalue())


def records(name):
    with (OUT/name).open() as f:
        return list(csv.DictReader(f))


def verify(write=False):
    f = records("forecast.csv")
    key = lambda row:(row["family"],row["variant"])
    w = json.loads((OUT/"polynomials.json").read_text())
    angular = {key(r):r for r in records("resolvents.csv") if int(r["bins"])==4096}
    need(set(w)=={"_".join(k) for k in angular} and len(w)==6)
    checked,steps = [],[]
    for k,row in sorted(angular.items()):
        x,gaps = check(*k,w["_".join(k)],[a for a in f if key(a)==k],row)
        checked.append(x)
        steps.extend(gaps)
    need(len(steps)==len(f)==len({a["id"] for a in f})==48)
    table(OUT/"bounds.csv",checked,write)
    table(OUT/"roundoff.csv",steps,write)
    print("Verified",len(w),"continuous schedules and",len(steps),"frozen forecasts.")


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write",action="store_true",help="update derived tables instead of comparing")
    verify(p.parse_args().write)
