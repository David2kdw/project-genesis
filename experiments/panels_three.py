"""Exhaust the three-observation aggregate law on a tiny label population."""
from __future__ import annotations

from dataclasses import replace

import numpy as np

from .common import table
from .panels import OUT,systems
from .panels_joint import pool_law,seated_vectors,seating,viable,scores


def three(m,K):
    """Return law of Z0,S0,Z1,S1,Z2 (A), of S0,S1,S2 (B), and last excess mean."""
    if K>9 or m.k>4:
        raise ValueError("tiny systems only")
    x = tuple(map(int,m.initial(K)))
    zmax = 2*K+1
    q = np.zeros((2*sum(x)+1,K+1,zmax,K+1,zmax),np.longdouble)
    for y,p0 in seated_vectors(pool_law(m,K,x,x),K,m.service.retry).items():
        a = sum(y)
        # Do not sort the new labels. Their order relative to y matters now.
        spread = np.zeros((2*a+1,K+1,zmax),np.longdouble)
        for w,p1 in seated_vectors(pool_law(m,K,y,x),K,m.service.retry,reduce=False).items():
            p2 = viable(m,K,w,y)
            spread[:,sum(w),:len(p2)] += p1[:,None]*p2[None,:]
        q[:,a,:len(spread)] += p0[:,None,None,None]*spread
    z = q.sum((0,2))
    u = z@seating(K,m.service.retry)
    if abs(u.sum()-1.)>5.e-13 or abs(q.sum()-1.)>5.e-13 or q.min()< -1.e-15:
        raise ArithmeticError("inconsistent probability mass")
    r,s,t = np.ogrid[:K+1,:K+1,:zmax]
    residual = t-s*(m.a+m.b*m.visibility*(r/K))
    return q,u,float((residual*z).sum())


def rows():
    for m in systems():
        if m.k>4:
            continue
        for K in (6,8):
            a,b,h = three(m,K)
            for opp in (False,True):
                minus = replace(m,delta=-m.delta if opp else 0.)
                p,q,w = three(minus,K)
                for key,x,y,n in (("ticket",a,p,2),("people",b,q,1)):
                    s2,j2 = scores(x.sum(tuple(range(-n,0))),y.sum(tuple(range(-n,0))))
                    s3,j3 = scores(x,y)
                    yield dict(k=m.k,K=K,initial=m.initial(K).sum(),obs=key,
                               compare="sign" if opp else "zero",tv2=s2,tv3=s3,q2=j2,q3=j3,
                               mean_last_excess=h,reference_mean_last_excess=w)
            print(m.k,K,flush=True)


if __name__=="__main__":
    table(OUT/"three.csv",rows())
