"""H1. Independent high-precision check of a singular resource limit.

Uses only the full retry end point. Arithmetic is *not* interval arithmetic.
The alphabet size here is mathematical. No arrays of that dimension are built.
"""
from __future__ import annotations

from functools import lru_cache

from mpmath import mp

from .common import table


def saddle(a):
    """One retry. Solve in the load z using S and its derivative."""
    def occupied(z):
        return -mp.expm1(-2*z-mp.expm1(-z))

    def gap(z):
        n = occupied(z)
        return (2*z/n-a)*(1-n)*(2-mp.exp(-z))-1

    scale = mp.sqrt(2*(1-a))
    z = mp.findroot(gap,(scale*mp.mpf(".75"),scale*mp.mpf("1.35")),tol=mp.eps*10)
    n = occupied(z)
    if not 0<z<3 or abs(gap(z))>mp.sqrt(mp.eps):
        raise ArithmeticError("unexpected stationary load")
    return (z-a*n)/(n*n),n


def kl(p,q):
    return p*mp.log(p/q)+(1-p)*mp.log((1-p)/(1-q))


def best(digits,*,L=".3",R=".97",decimal=None):
    with mp.workdps(decimal or max(56,4*digits+45)):
        L,R = mp.mpf(L),mp.mpf(R)
        C = mp.expm1(L)
        eps = mp.mpf(10)**(-digits)
        s = mp.log(1/eps)
        g = 1-eps
        floor = saddle(g)[0]/(g*R)
        guard = mp.sqrt(mp.eps)
        if floor>=1:
            raise ValueError("no feasible solutions")

        @lru_cache(None)
        def row(d):
            q = mp.mpf(1)/d
            a = g*(1-R*C*q*(1-q)/(1+C*q))
            b,n = saddle(a)
            p = q+b/(g*R)
            return (kl(p,q) if p<1 else mp.inf,d,p,q,n)

        def support(A,B):
            # Parameterize an interval in q; both tangents at feasible endpoints are valid.
            z,_,p,q,_ = A
            if p>=1:
                return -mp.inf
            x,y = B[2:4]
            return min(z,z+mp.log(p/(1-p)/(q/(1-q)))*(x-p)+(q-p)/(q*(1-q))*(y-q))

        # One large interval and uneven split, chosen independently of the float code.
        end = 3
        optimum = row(2)
        while True:
            optimum = min(optimum,row(end))
            z = optimum[0]
            qtail = mp.mpf(1)/(end+1)
            if 2*qtail<1-floor and kl(qtail+floor,qtail)>z+guard:
                break
            end *= 3
            if end>10**(digits+14):
                raise ArithmeticError("infinite alphabet tail unresolved")

        todo = [(2,end)]
        while todo:
            first,last = todo.pop()
            a,b = row(first),row(last)
            optimum = min(optimum,a,b)
            if a[2]>=1 and b[2]>=1 or last-first<=1:
                continue
            if max(support(a,b),support(b,a))>optimum[0]+guard:
                continue
            m = first+max(1,2*(last-first)//5)
            todo.extend([(first,m),(m,last)])

        info,d,p,q,n = optimum
        b0 = mp.sqrt(2*eps)/R
        leading = b0*s/2
        refined = b0*(s/2+mp.log(s)+mp.log(C/(2*mp.sqrt(2))))
        target = R*C*s/(4*eps)
        left = row(d-1)[0] if d>2 else mp.inf
        right = row(d+1)[0]
        if min(left,right)<info:
            raise ArithmeticError("neighbour lower")
        return dict(loss_power=digits,loss=mp.nstr(eps,3),size=d,nats=mp.nstr(info,28),
                    required=mp.nstr(p,23),density=mp.nstr(n,23),neighbour_gap=mp.nstr(min(left,right)-info,14),
                    tail_first=end+1,tail_bound=mp.nstr(kl(qtail+floor,qtail),20),
                    evaluations=row.cache_info().currsize,decimal=mp.dps,
                    size_asym=float(target),size_ratio=float(d/target),density_ratio=float(n/(b0*R)),
                    leading=float(leading),refined=float(refined),info_ratio=float(info/leading),
                    scaled_residual=float((info-refined)/b0))


def run():
    rows = []
    for j in (1,2,3,4,5,6,7,8,9,10,12,16,24,32,48):
        a = best(j)
        if j in (2,7,12,32):
            check = best(j,decimal=a["decimal"]+27)
            if any(check[k]!=a[k] for k in ("nats","size","density","required","neighbour_gap")):
                raise ArithmeticError("precision sensitivity")
        rows.append(a)
        print(j,a["size"],a["evaluations"],a["size_ratio"],a["scaled_residual"],flush=True)
    table("results/traffic/precision.csv",rows)


if __name__=="__main__":
    run()
