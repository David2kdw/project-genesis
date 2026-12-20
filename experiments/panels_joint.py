"""H2d deterministic joint laws, retaining the hidden first counts.

First transition by a site DP over remaining marks and per-label viable counts.
Second observation by a polynomial conditioning on the number of old marks hit.
No local Gaussian approximations or random numbers in these tables.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import replace
from functools import lru_cache
from math import comb

import numpy as np

from .panels import OUT,systems
from .common import table
from .audience_reference import seats
from genesis.panels import design


def pool_law(m,K,current,previous):
    """Joint probabilities of the viable ticket vector from fixed label counts."""
    A = np.array(current)
    if np.prod(1+2*A,dtype=float)*np.prod(1+np.asarray(previous),dtype=float)>5.e7:
        raise ValueError("enumeration too large")
    blank,mark = m.rule.delivered()[0,[-1,0]].astype(np.longdouble)
    blank /= blank.sum()
    mark /= mark.sum()
    t = m.access.astype(np.longdouble)
    laws = t[...,None]*mark+(1-t[...,None])*blank
    shape = (1,)*m.k
    dp = {tuple(previous):np.ones(shape,dtype=np.longdouble)}
    remain = K
    for i in np.repeat(np.arange(m.k),A):
        shape = list(shape)
        shape[i] += 2
        shape = tuple(shape)
        out = defaultdict(lambda:np.zeros(shape,dtype=np.longdouble))
        for w,v in dp.items():
            for j,count in enumerate([*w,remain-sum(w)]):
                if not count:
                    continue
                a = list(w)
                law = blank
                if j<m.k:
                    a[j] -= 1
                    law = laws[i,j]
                dest = out[tuple(a)]
                for q,prob in enumerate(law*count/remain):
                    idx = (slice(None),)*i+(slice(q,q+shape[i]-2),)
                    dest[idx] += prob*v
        dp = out
        remain -= 1
    return sum(dp.values())


@lru_cache
def seating(K,eta):
    """Exact recurrence for first and second hits, up to 2K viable attempts."""
    v = np.zeros((2*K+1,K+1),np.longdouble)
    for z in range(2*K+1):
        for f,p in seats(K,K,z,1.):
            for r,q in seats(K,K-f,z-f,eta):
                v[z,r+f] += p*q
    return v/v.sum(1)[:,None]


def seated_vectors(pool,K,eta,reduce=True):
    """Joint law of viable total and seated vector, summing identical label permutations."""
    total = sum(np.indices(pool.shape,sparse=True))
    q = np.arange(total.max()+1)
    a = (q[:,None]==total.ravel()).reshape(len(q),*pool.shape)*pool
    # Transform outcome probabilities to joint binomial moments, keeping z.
    for size in pool.shape:
        transform = np.array([[comb(i,j) for j in range(size)] for i in range(size)],np.longdouble)
        a = np.tensordot(a,transform,axes=([1],[0]))
    cond = seating(K,eta)
    divisor = np.array([[comb(int(i),j) if i>=j else 1 for j in range(K+1)]
                        for i in q],np.longdouble)
    choice = cond[q]/divisor
    records = defaultdict(lambda:np.zeros(len(q),np.longdouble))
    for x in np.ndindex(pool.shape):
        s = sum(x)
        if s<=K:
            key = tuple(sorted(x)) if reduce else x
            records[key] += a[(slice(None),)+x]*choice[:,s]
    if abs(sum(records.values()).sum()-1.)>2.e-13:
        raise ArithmeticError("first transition mismatch")
    return records


def contractions(x,y,K):
    """Coefficients in (5) for arbitrary counts of current and old labels."""
    A,B = sum(x),sum(y)
    v = [1]
    for a,b in zip(x,y):
        g = [1]
        for j in range(1,min(a,b)+1):
            g.append(g[-1]*(a+1-j)*(b+1-j)//j)
        out = [0]*(len(v)+len(g)-1)
        for i,c in enumerate(v):
            for j,d in enumerate(g):
                out[i+j] += c*d
        v = out
    k = len(x)
    v.extend([0]*(min(A,B)-len(v)+1))
    den = 1
    for j in range(1,len(v)):
        den *= j*k
        v[j] *= den
    d = 1
    numbers = []
    for j in range(len(v)):
        numbers.append(np.longdouble(v[0])/np.longdouble(d))
        for i in range(len(v)-j-1):
            v[i] = v[i+1]-(A-i-j)*(B-i-j)*v[i]
        d *= (K-j)*(j+1)*k
    return np.array(numbers)


@lru_cache(maxsize=512)
def basis(m,K,A,B):
    blank,mark = m.rule.delivered()[0,[-1,0]].astype(np.longdouble)
    blank /= blank.sum()
    mark /= mark.sum()
    R = blank+m.visibility*(mark-blank)
    D = m.delta*(mark-blank)
    def powers(x):
        p = [np.ones(1,np.longdouble)]
        for _ in range(A):
            p.append(np.convolve(p[-1],x))
        return p
    u,r,d = map(powers,(blank,R,D))
    out = []
    for j in range(min(A,B)+1):
        s = A-j
        v = np.zeros(2*s+1,np.longdouble)
        for l in range(max(0,s-K+B),min(s,B-j)+1):
            v += (np.longdouble(comb(B-j,l)*comb(K-B,s-l))/np.longdouble(comb(K-j,s))
                  *np.convolve(r[l],u[s-l]))
        out.append(np.convolve(v,d[j]))
    return np.array(out)


def viable(m,K,x,y):
    return contractions(x,y,K)@basis(m,K,sum(x),sum(y))


def joint(m,K):
    """Laws (Z0, S0, Z1) and (S0, S1). S1 adds nothing given Z1."""
    x = tuple(map(int,m.initial(K)))
    pool = pool_law(m,K,x,x)
    a = np.zeros((2*sum(x)+1,K+1,2*K+1),np.longdouble)
    for y,mass in seated_vectors(pool,K,m.service.retry).items():
        p = viable(m,K,y,x)
        a[:,sum(y),:len(p)] += mass[:,None]*p
    b = a.sum(0)@seating(K,m.service.retry)
    if abs(a.sum()-1.)>2.e-13 or abs(b.sum()-1.)>2.e-13 or a.min()< -1.e-16 or b.min()< -1.e-16:
        raise ArithmeticError("second transition mismatch")
    return a,b


def scores(p,q):
    d = p-q
    s = (p+q)/2
    ok = s>0
    return float(np.abs(d).sum()/2),float((d[ok]**2/s[ok]).sum())


def two_dates():
    for m in systems():
        sizes = {2:(6,12,18,24,36),3:(6,12,18,24,30,36),4:(12,24,32),
                 5:(8,12)}[m.k]
        for K in sizes:
            plus = joint(m,K)
            for opposite in (False,True):
                ref = joint(replace(m,delta=-m.delta if opposite else 0.0),K)
                for key,x,y in zip(("ticket","people"),plus,ref):
                    l = design(m,opposite,key,1)
                    p,c = design(m,opposite,key,2)
                    tv,quad = scores(x,y)
                    t1,q1 = scores(x.sum(-1),y.sum(-1))
                    yield dict(k=m.k,K=K,initial=m.initial(K).sum(),obs=key,
                               compare="sign" if opposite else "zero",tv1=t1,tv2=tv,q1=q1,q2=quad,
                               theory1=l[1]/K**l[0],theory2=c/K**p,
                               ratio1=q1*K**l[0]/l[1] if c else None,
                               ratio2=quad*K**p/c if c else None)
            print(m.k,K,flush=True)


if __name__=="__main__":
    table(OUT/"two.csv",two_dates())
