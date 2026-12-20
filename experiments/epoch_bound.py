"""D2e. Integer enclosures independent of adaptive and Gauss-Legendre quadrature."""
from __future__ import annotations

from fractions import Fraction as F
from math import isqrt

from .common import table
from .epoch_paths import OUT

S = 10**20
GRID = 10**10
SLACK = S//10**9
BUDGETS = (1,4,16)


def up(n,d):
    return -((-n)//d)


def constants():
    def atan(n):
        low = sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(20))
        return low,low+F(1,41*n**41)
    a,b = atan(5)
    c,d = atan(239)
    pi_lo = int((16*a-4*d)*S)
    pi_hi = int((16*b-4*c)*S)+1
    ln = sum(F(2,(2*j+1)*3**(2*j+1)) for j in range(24))
    ln_lo = int(ln*S)
    ln_hi = int((ln+F(3,3**49))*S)+1
    # 2 sqrt(2)/(exp(8*pi)-1) + (4/pi) exp(-8*pi) < 1e-9
    assert pi_lo>3*S and 27**24 > (6*10**9+1)*10**24
    assert 27**60>10**80
    return pi_lo,pi_hi,ln_lo,ln_hi


PI_LO,PI_HI,LN_LO,LN_HI = constants()


def exp_tables():
    lo,hi = [],[]
    for j in (10,7,4,1):
        term = x = F(1)
        for k in range(1,24):
            term *= F(-1,k*10**j)
            x += term
        l = int(x*S)
        h = int((x-term/(24*10**j))*S)+1
        a,b = [S],[S]
        for i in range(999):
            a.append(a[-1]*l//S)
            b.append(up(b[-1]*h,S))
        lo.append(a)
        hi.append(b)
    return lo,hi


LO,HI = exp_tables()


def expo(x,tables):
    """Express the exponent in four base-1000 digits at 1e-10 resolution."""
    a,b = divmod(x,1000)
    c,d = divmod(a,1000)
    e,f = divmod(c,1000)
    return tables[0][b]*tables[1][d]*tables[2][f]*tables[3][e]


def lower(x):
    if x<0:
        raise ValueError("negative argument")
    if x>=60*S:
        return 0
    return expo(up(x,GRID),LO)//(S**3)


def upper(x):
    if x<0:
        raise ValueError("negative argument")
    if x>=60*S:
        return 1
    return min(S,up(expo(x//GRID,HI),S**3))


def spectrum():
    t = []
    for i in range(129):
        a,b = lower(up(PI_HI*i,16)),upper(PI_LO*i//16)
        divisor = 16 if not i else 8
        lo = 2*a*S*S//((S*S+a*a)*divisor)
        hi = up(2*b*S*S,(S*S+b*b)*divisor)
        t.append((64+i*i,lo,hi)) # lambda=(64+i²)/128
    return t


RULE = spectrum()


def positive(x,z):
    """Bounds for Psi and, when requested, the exact/blank Poisson mixture."""
    v,w = [0]*4,[0]*4
    for k,lo,hi in RULE:
        l,r = lower(up(x*k,128)),upper(z*k//128)
        v[0] += lo*l
        w[0] += hi*r
        for j,b in enumerate(BUDGETS,1):
            v[j] += lo*lower(b*(S-l))
            w[j] += hi*upper(b*(S-r))
    return [(max(0,a//S-SLACK),min(S,up(b,S)+SLACK)) for a,b in zip(v,w)]


def psi(x,z):
    """Bounds for Psi, arguments given upper bound first, lower bound second."""
    v=w=0
    for k,lo,hi in RULE:
        v += lo*lower(up(x*k,128))
        w += hi*upper(z*k//128)
    return max(0,v//S-SLACK),min(S,up(w,S)+SLACK)


def at(y):
    # Bound the two kinds of conditional risk, multiplied by exp(-y²).
    a,b = y*y//S,up(y*y,S)
    lo,hi = lower(b),upper(a)
    (p,q),*e = positive(8*b,8*a)
    n = [psi(up(2*j*LN_HI*(S-p),S), 2*j*LN_LO*(S-q)//S) for j in BUDGETS]
    return [(l*lo,r*hi) for l,r in n+e]


def certify():
    # Integrate 2/sqrt(pi) y² exp(-y²) times the conditional risk. Each
    # decreasing factor is bracketed by its two endpoint values.
    points = [0,S//1000]
    while points[-1]<8*S:
        points.append(min(8*S,up(1003*points[-1],1000)))
    lo = [0]*6
    hi = [0]*6
    previous = at(0)
    for a,b in zip(points[:-1],points[1:]):
        curr = at(b)
        for i in range(6):
            lo[i] += (b**3-a**3)*curr[i][0]
            hi[i] += (b**3-a**3)*previous[i][1]
        previous = curr
    c = isqrt(4*S**3//PI_HI)
    d = isqrt(4*S**3//PI_LO)+1
    low = [c*j//(3*S**5) for j in lo]
    high = [up(d*j,3*S**5)+6 for j in hi] # includes y > 8
    for i,b in enumerate(BUDGETS):
        x,y = low[i],high[i]
        v,w = low[i+3],high[i+3]
        if not (x<=y<v<=w or v<=w<x<=y):
            raise ArithmeticError((b,x,y,v,w))
        yield dict(b=b,n_lo=x,n_hi=y,e_lo=v,e_hi=w,scale=S,smaller="N" if y<v else "E",
                   intervals=len(points)-1)


if __name__=="__main__":
    rows = list(certify())
    for r in rows:
        print(r)
    table(OUT/"certified.csv",rows)
