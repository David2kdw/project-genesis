"""D1g. Design matched binary observations under uncertain reliability."""
from __future__ import annotations

from itertools import product
from math import atan2,ceil,log,pi,sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.special import logsumexp
from scipy.stats import binom

from .common import table
from .mixture import update

OUT = Path("results/linkage")


def directions(horizon):
    """Use separate angular legs, retaining very small correlations."""
    pa,deficits = [],[]
    def curve(rule):
        scores = []
        v = 1.
        for s in range(1,horizon):
            x,y = sqrt(v),0.
            for t in range(s+1,horizon+1):
                w = update(rule,t-1)
                x,y = float(w)*x,np.hypot(float(w)*y,float(1-w))
                scores.append(2*atan2(x,y)/pi)
                if rule=="half":
                    pa.append((s,t))
                else:
                    deficits.append(2*atan2(y,x)/pi)
            u = float(update(rule,s))
            v = u*u*v+(1-u)**2
        return np.array(scores)
    a,b = curve("half"),curve("reflected")
    if not (np.all(a<=b+1.e-13) and np.all(a>0) and np.all(a<=.5+1.e-13)
            and a[0]==b[0]==.5):
        raise ValueError("directions outside assumptions")
    return pa,a,b,np.array(deficits)


def bound(a,b,low,common,deficits=None):
    if not 0<low<=1:
        raise ValueError("invalid reliability floor")
    solo = low*b-a
    joint = low*(b-a)/(1+2*a)
    # Avoid rounding near-unit correlations into thousands of false ties.
    if deficits is None:
        deficits = 1-b
    ds,dm = low*deficits+a,low*(deficits+3*a)/(1+2*a)
    i,j = int(np.argmin(ds)),int(np.argmin(dm))
    if common and dm[j]<ds[i]:
        return j,joint[j],2*a[j]/(1+2*a[j]),joint[j]/2
    return i,max(0.,solo[i]),0.,.5*(a[i]+low*b[i])


def optimize(a,b,low,common,*,tight=True):
    """Maximize worst signed gap over all unit-L1 normals via linear programming."""
    if common:
        rows = [np.r_[s*b-r*a,r*a-s*b] for r,s in product((low,1.),repeat=2)]
    else:
        rows = [np.r_[low*b-a,low*a-b]]
    m = 2*len(a)
    rows = np.column_stack([-np.array(rows),np.ones(len(rows))])
    solution = linprog(np.r_[np.zeros(m),-1.],
        A_ub=np.vstack((rows,np.r_[np.ones(m),0.])),b_ub=np.r_[np.zeros(len(rows)),1.],
        method="highs",options={"primal_feasibility_tolerance":1.e-10,
                                "dual_feasibility_tolerance":1.e-10} if tight else None)
    if not solution.success:
        raise ArithmeticError(solution.message)
    return float(-solution.fun)


def scenarios():
    out = []
    for t in (3,4,5,6,8,10,20,50,100):
        pairs,a,b,deficits = directions(t)
        for low,common in product((.01,.05,.1,.25,.4,.6,.9,1.),(True,False)):
            idx,gap,w,h = bound(a,b,low,common,deficits)
            lp = optimize(a,b,low,common)
            pilot = optimize(a,b,low,common,tight=False)
            if abs(lp-gap)>1.e-8:
                raise ArithmeticError("optimizer mismatch")
            if gap>0:
                target = 8*log(10)/gap**2
                m,n = ceil(w*target),ceil((1-w)*target)
                cost = m+n
                denom = (w*w/m if m else 0)+(1-w)**2/n
                if (np.exp(-gap**2/(8*denom))>.1+1.e-10
                        or cost>ceil(target)+1 or cost<ceil(target)):
                    raise ArithmeticError("rounding failed")
            else:
                cost=m=n=w=h=""
            out.append(dict(horizon=t,low=low,mode="shared" if common else "variable",
                            choices=len(a),s=pairs[idx][0] if gap else "",t=pairs[idx][1] if gap else "",
                            gap=gap,lp=lp,error=abs(gap-lp),default_error=abs(gap-pilot),
                            shortfall=format((low*(deficits[idx]+3*a[idx])/(1+2*a[idx])
                                       if w else min(low,low*deficits[idx]+a[idx])), ".17g"),
                            calibration=w,threshold=h,
                            count_cal=m,count_test=n,total=cost))
    return out


def sumrisk(m,n,w,h,p,q,alt,*,return_log=False):
    """Error if (1-w)Z_test - w Z_cal > h selects reflected.

    p and q denote agreement probabilities, where a success scores +1.
    Strict comparison. Sum the exact conditional binomial tails numerically.
    """
    k = np.arange(m+1)
    score_cal = 2*k/m-1
    cutoff = np.floor(n*(1+(h+w*score_cal)/(1-w))/2)
    tails = binom.cdf(cutoff,n,q) if alt else binom.sf(cutoff,n,q)
    result = float(np.dot(binom.pmf(k,m,p),tails))
    if not return_log:
        return result
    # Very small conditional tails can disappear in double precision.
    ln = binom.logpmf(np.arange(n+1),n,q)
    cumulative = np.logaddexp.accumulate(ln if alt else ln[::-1])
    i = np.asarray(cutoff if alt else n-1-cutoff,dtype=int)
    logtails = np.where(i<0,-np.inf,cumulative[np.clip(i,0,n)])
    logprob = logsumexp(binom.logpmf(k,m,p)+logtails)
    if result>=1.e-290 and abs(log(result)-logprob)>1.e-8:
        raise ArithmeticError("log-tail discrepancy")
    return (result if result>1.e-290 else ""),logprob/log(10)


def sensitivities():
    pairs,a,b,deficits = directions(5)
    i,gap,w,h = bound(a,b,.1,True)
    target = 8*log(10)/gap**2
    m,n = ceil(w*target),ceil((1-w)*target)
    out = []
    for l,r in product((0.,.01,.05,.1,.15,.2,.25,.5,.75,1.),repeat=2):
        p = .5+l/4
        u,v = (.5+r*k[i]/2 for k in (a,b))
        x,lx = sumrisk(m,n,w,h,p,u,False,return_log=True)
        y,ly = sumrisk(m,n,w,h,p,v,True,return_log=True)
        out.append(dict(r_cal=l,r_test=r,n_cal=m,n_test=n,half=x,reflected=y,
                        log10_half=lx,log10_reflected=ly,actual_case=int(l==r and l>=.1)))
    return out


if __name__=="__main__":
    table(OUT/"allocations.csv",scenarios())
    table(OUT/"sensitivity.csv",sensitivities())
