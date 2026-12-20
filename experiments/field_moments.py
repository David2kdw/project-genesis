"""I3. Moment bounds and explicit positive mixtures for the six candidates.

We certify the endpoints with interval elimination, independently of the
high-precision node and weight calculations used to illustrate the witnesses.
"""
from __future__ import annotations

from math import comb

from mpmath import mp

from .common import table
from .field_bounds import conditional_void, records
from .field_fit import OUT
from .provision_proof import Box, SCALE, ceil, num


def moments(candidate):
    m = int(candidate["m"])
    psi,a,b,q = [num(candidate[k]) for k in ("psi","a","b","q")]
    v = [1-psi+psi*u for u in conditional_void(a,b,q,m)]
    return [sum((-1)**j * comb(k,j) * v[j] for j in range(k+1)) for k in range(m+1)]


def weighted(seq, left, right):
    """Moments of u**left * (1-u)**right dG, with binary exponents."""
    s = seq[1:] if left else seq
    if right:
        return [a-b for a,b in zip(s,s[1:])]
    return list(s)


def hankel(s, r, shift=0):
    return [s[j+shift:j+shift+r] for j in range(r)]


def last_pivot(A):
    """Without pivoting. A negative pivot excludes positive definiteness."""
    while len(A)>1:
        pivot = A[0][0]
        if pivot.hi < 0:
            return pivot
        if pivot.lo <= 0:
            raise ArithmeticError("ambiguous pivot")
        A = [[v - row[0]*u/pivot for v,u in zip(row[1:],A[0][1:])] for row in A[1:]]
    return A[0][0]


def endpoints(seq, digits=32):
    """All intervals are outward rounded. Return bounds on positive mass
    and on the largest possible minimum value of U over the support.
    """
    m = len(seq)-1
    r,odd = divmod(m,2)
    if m < 2:
        raise ValueError("need two or more moments")
    A = hankel(weighted(seq,0,odd), r+1)
    zero = last_pivot([row[::-1] for row in A[::-1]])
    if zero.lo <= 0 or zero.hi >= SCALE:
        raise ArithmeticError("not interior")
    s = weighted(seq,0,1-odd)
    n = r+odd

    def smaller(z):
        h = [b-z*a for a,b in zip(s,s[1:])]
        t = last_pivot(hankel(h,n))
        if t.lo <= 0 <= t.hi:
            raise ArithmeticError("uncertain definiteness")
        return t.lo>0
    lo,hi = 0,10**digits
    if not smaller(num(0)) or smaller(num(1)):
        raise ArithmeticError("lower support not bounded")
    while hi-lo > 1:
        mid = (lo+hi)//2
        z = num(mid)/10**digits
        if smaller(z):
            lo = mid
        else:
            hi = mid
    bottom = Box(lo*SCALE//10**digits,ceil(hi*SCALE,10**digits))
    return 1-zero, bottom


def witness(seq, mode):
    """Gaussian nodes for a tilted measure, then interpolatory weights."""
    m = len(seq)-1
    r,odd = divmod(m,2)
    with mp.workdps(110):
        s = [mp.mpf(v.lo+v.hi)/(2*SCALE) for v in seq]
        if mode == "min_positive":
            W = weighted(s,1,odd)
            count = r
            fixed = [mp.mpf(0)] + ([mp.mpf(1)] if odd else [])
        elif mode == "max_floor":
            W = weighted(s,0,1-odd)
            count = r+odd
            fixed = [] if odd else [mp.mpf(1)]
        else:
            raise ValueError(mode)
        C = mp.cholesky(mp.matrix(hankel(W,count)))
        B = mp.inverse(C)
        H = B*mp.matrix(hankel(W,count,1))*B.T
        roots = list(mp.eigsy(H,eigvals_only=True))
        if not all(0<u<1 for u in roots):
            raise ArithmeticError("interior nodes")
        xs = sorted(roots+fixed)
        V = mp.matrix([[x**j for x in xs] for j in range(len(xs))])
        ws = list(mp.lu_solve(V,mp.matrix(s[:len(xs)])))
        if min(ws)<=0:
            raise ArithmeticError("nonpositive mass")
        err = max(abs(sum(w*x**j for w,x in zip(ws,xs))-ref) for j,ref in enumerate(s))
        if err > mp.mpf("1e-72"):
            raise ArithmeticError("moment mismatch")
        return [(mp.nstr(x,44),mp.nstr(w,44)) for x,w in zip(xs,ws)]


def verify_rounded(pairs, seq):
    weights = [(num(x),num(w)) for x,w in pairs]
    powers = [num(1)]*len(weights)
    for desired in seq:
        actual = sum(p*w for p,(_,w) in zip(powers,weights))
        if (actual-desired).abs_upper().hi >= SCALE//10**40:
            raise ArithmeticError("decimal witness error")
        powers = [p*x for p,(x,_) in zip(powers,weights)]


def run():
    bounds, dist = [], []
    for r in records("candidates.csv"):
        name = r["name"]
        s = moments(r)
        positive, floor = endpoints(s)
        row = dict(name=name, visits=int(r["m"]), fitted_psi=r["psi"], denominator=10**30)
        for kind, z in (("positive",positive),("floor",floor)):
            row[kind+"_lo"] = z.lo*row["denominator"]//SCALE
            row[kind+"_hi"] = ceil(z.hi*row["denominator"],SCALE)
        bounds.append(row)
        for mode in ("min_positive","max_floor"):
            pairs = witness(s,mode)
            verify_rounded(pairs,s)
            check = num(pairs[0][0]) if mode=="max_floor" else 1-num(pairs[0][1])
            target = floor if mode=="max_floor" else positive
            if min(abs(check.lo-target.hi),abs(check.hi-target.lo)) > SCALE//10**30:
                raise ArithmeticError("bound discrepancy")
            for j,(x,w) in enumerate(pairs):
                dist.append(dict(name=name,mode=mode,atom=j,u=x,weight=w))
    table(OUT/"moment_bounds.csv",bounds)
    table(OUT/"witnesses.csv",dist)


if __name__ == "__main__":
    run()
