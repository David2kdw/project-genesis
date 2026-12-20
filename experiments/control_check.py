"""Independent Bellman, terminal budget and path checks for the finite controls."""
from __future__ import annotations

import argparse
from bisect import bisect_left
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import product
from math import log,sqrt

import numpy as np

from genesis.control import Control
from genesis.reserve_exact import Ladder
from genesis.settled import Settled

from .common import table
from .control import OUT,SETTINGS


def _concave(points):
    """Upper hull from actual endpoint values, removing redundant atoms."""
    hull=[]
    for x,y in sorted(points):
        while len(hull)>1:
            (s,a),(t,b)=hull[-2:]
            if (b-a)*(x-t)>(y-b)*(t-s):
                break
            hull.pop()
        hull.append((x,y))
    xs,ys=zip(*hull)

    def value(x):
        i=bisect_left(xs,x)
        if xs[i]==x:
            return ys[i]
        return ys[i-1]+(ys[i]-ys[i-1])*(x-xs[i-1])/(xs[i]-xs[i-1])

    return xs,value


def audit(obj):
    """Compare both sides on the full set of possible slope-change endpoints.

    This maximizes directly over allocations without using the marginal
    recursion, the policy, or its threshold ordering to compute the RHS.
    """
    settled=isinstance(obj,Settled)
    start,lo=(obj.start,Q(1)) if settled else (Q(1),Q(0))
    if start>obj.cap:
        if obj.mean!=0:
            raise ArithmeticError("positive duration at infeasible stock")
        return 0
    knots={obj.level(j) for j in range(obj.n+1)}|{lo,start,obj.cap}
    if settled:
        knots.add(obj.contact)
    actual={x:obj.value(x) for x in knots}
    levels,v=_concave(actual.items())
    # The maximum over piecewise linear curves can only switch slope at a
    # sum of breakpoints. Include every such sum, and also all LHS kinks.
    check=knots|{(x+y)/obj.lam for x in levels for y in levels}
    cases=0
    for x in sorted(z for z in check if start<=z<=obj.cap):
        budget=obj.lam*x
        candidates=set(levels)|{budget-y for y in levels}
        rhs=1+max(obj.p*v(y)+(1-obj.p)*v(budget-y)
                  for y in candidates if lo<=y<=obj.cap and lo<=budget-y<=obj.cap)
        if obj.value(x)!=rhs:
            raise ArithmeticError(("Bellman direct",x,obj.value(x),rhs))
        y,z=obj.allocation(x)
        if y+z!=budget or 1+obj.p*v(y)+(1-obj.p)*v(z)!=rhs:
            raise ArithmeticError(("allocation",x,y,z))
        laws=obj.work_law(x)
        target=Q(1)
        cost=0
        for p,law in zip((obj.p,1-obj.p),laws):
            if sum(prob for prob,t in law)!=1:
                raise ArithmeticError("unnormalized kernel")
            for prob,t in law:
                to=obj.c*x*t
                if not lo<=to<=obj.cap or (not settled and 0<to<1):
                    raise ArithmeticError("invalid outcome stock")
                cost+=prob*t
                target+=p*prob*obj.value(to)
        if target!=rhs or cost!=2:
            raise ArithmeticError(("returned factors",x,cost,target,rhs))
        cases+=1
    return cases


def linear_solve(matrix,rhs):
    """Tiny dense exact Gauss-Jordan system, independent of first-step recursions."""
    rows=[list(row)+[v] for row,v in zip(matrix,rhs)]
    n=len(rows)
    for i in range(n):
        j=next(j for j in range(i,n) if rows[j][i]!=0)
        rows[i],rows[j]=rows[j],rows[i]
        rows[i]=[Q(x,rows[i][i]) for x in rows[i]]
        for j in range(n):
            if i!=j:
                rows[j]=[x-rows[j][i]*y for x,y in zip(rows[j],rows[i])]
    return [row[-1] for row in rows]


def transitions(obj,probability):
    """Build finite chain on distinct stocks, resolving branch means by lotteries."""
    settled=isinstance(obj,Settled)
    states=sorted({obj.level(i) for i in range(obj.n+1)})
    matrix=[]
    for x in states:
        row=[Q(0)]*len(states)
        for p,y in zip((probability,1-probability),obj.allocation(x)):
            j=bisect_left(states,y)
            a=states[j-1] if j else (Q(1) if settled else Q(0))
            if y<a:
                raise ArithmeticError("unattainable target")
            f=(y-a)/(states[j]-a)
            row[j]+=p*f
            if j>0:
                row[j-1]+=p*(1-f)
        matrix.append(row)
    return states,matrix


def chain_check(obj):
    states,matrix=transitions(obj,obj.p)
    n=len(states)
    a=[[int(i==j)-z for j,z in enumerate(row)] for i,row in enumerate(matrix)]
    mean=linear_solve(a,[1]*n)
    second=linear_solve(a,[2*x-1 for x in mean])
    if mean!=[obj.value(x) for x in states]:
        raise ArithmeticError("mean does not match true active values")
    if isinstance(obj,Settled):
        _,uniform=transitions(obj,Q(1,2))
        b=[[int(i==j)*obj.c-z for j,z in enumerate(row)] for i,row in enumerate(uniform)]
        expense=linear_solve(b,[1-sum(row) for row in uniform])
        if expense!=states:
            raise ArithmeticError("uniform exponential time budget failed")
        endpoint=Settled(obj.ratio,obj.k,obj.anchors[1])
        walk=Ladder(endpoint.n,endpoint.p,endpoint.k)
        if endpoint.mean!=walk.full_mean() or endpoint.fraction!=1:
            raise ArithmeticError("unrandomized endpoint check failed")
    return n,mean[-1],second[-1]


def bellman(arg):
    label,(rr,k),units=arg
    r=Q(rr)
    cap={"star":Q(1),"tiny":Q(2)/(r+r**-k),"odd":Q(13,10)}.get(units,
             r**units if type(units) is int else None)
    obj=(Settled if label=="total" else Control)(r,k,cap)
    cases=audit(obj)
    if cases:
        length,mean,_=chain_check(obj)
    else:
        length,mean=0,Q(0)
    return dict(mode=label,ratio=rr,k=k,capacity=str(cap),scale=units,
                checks=cases,active=length,mean=float(mean),budget=int(label=="total" and cases>0))


def samples(obj,seed,size):
    """Uncensored lifetimes driven by input draws and endpoint lotteries."""
    states=sorted({obj.level(i) for i in range(obj.n+1)})
    # Offset 1 for terminal state index 0. Use inverse-CDF on each branch.
    atoms=np.array([1 if isinstance(obj,Settled) else 0]+[float(x) for x in states])
    upper=[[0,0]]
    fractions=[[0.,0.]]
    for x in states:
        targets=np.array([float(y) for y in obj.allocation(x)])
        j=np.maximum(1,np.searchsorted(atoms,targets))
        upper.append(j)
        fractions.append((targets-atoms[j-1])/(atoms[j]-atoms[j-1]))
    upper=np.array(upper)
    fractions=np.array(fractions)
    rng=np.random.default_rng(seed)
    alive=np.arange(size)
    at=np.full(size,len(states))
    times=np.zeros(size,dtype=np.int64)
    while len(at):
        times[alive]+=1
        events=(rng.random(len(at))>=float(obj.p)).astype(int)
        at=upper[at,events]-(rng.random(len(at))>=fractions[at,events])
        keep=at>0
        at,alive=at[keep],alive[keep]
    return times


def sample_job(pair):
    i,(label,r,k,units)=pair
    obj=(Settled if label=="total" else Control)(r,k,Q(r)**units)
    seed=78830000+i
    count=32768
    _,mean,second=chain_check(obj)
    times=samples(obj,seed,count)
    se=sqrt(float(second-mean*mean)/count)
    _,matrix=transitions(obj,obj.p)
    mat=np.array(matrix,dtype=float)
    for scale in (.5,1.,2.,4.):
        t=int(scale*mean)
        truth=np.linalg.matrix_power(mat,t)[-1].sum()
        pr=np.mean(times>t)
        se_p=sqrt(max(0.,truth*(1-truth)/count))
        yield dict(mode=label,ratio=r,k=k,units=units,seed=seed,size=count,
                   mean=float(mean),sample=times.mean(),expected_se=se,
                   observed_se=times.std(ddof=1)/sqrt(count),z=(times.mean()-float(mean))/se,
                   t=t,scale=scale,survival=truth,observed=pr,survival_se=se_p,
                   survival_z=(pr-truth)/se_p if se_p else "")


def ledger():
    """A single marked path with exact factors and no spill or terminal debt."""
    obj=Settled('3/2',3,Q(3,2)**3)
    seed=855001
    rng=np.random.default_rng(seed)
    x=obj.cap
    t=0
    while x>=obj.start:
        t+=1
        coin=rng.random()
        i=int(coin>=float(obj.p))
        laws=obj.work_law(x)
        row=laws[i]
        z=rng.random()
        prob,factor=row[0 if z<float(row[0][0]) else -1]
        stock=obj.c*x*factor
        if not 1<=stock<=obj.cap or sum(v*p for law in laws for p,v in law)!=2:
            raise ArithmeticError("energy ledger failed")
        yield dict(seed=seed,t=t,stock=str(x),before=log(float(x)),coin=coin,
                   innovation=i,lottery=z,prob=str(prob),factor=str(factor),
                   work=log(float(factor)),load=-log(float(obj.c)),after=log(float(stock)),
                   next_stock=str(stock),spill=0,dead=int(stock<obj.start))
        x=stock


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    small=[(label,setting,unit) for label,setting,unit in
           product(("relaxed","total"),SETTINGS,("star","tiny","odd",1,2,3))
           if setting[0]!="7/4" or unit in ("star","tiny")]
    with ProcessPoolExecutor(args.workers) as pool:
        table(OUT/"bellman.csv",pool.map(bellman,small))
    scenarios=list(product(("relaxed","total"),("6/5","4/3","3/2"),(3,),(1,2,3)))
    table(OUT/"samples.csv",(row for pair in enumerate(scenarios) for row in sample_job(pair)))
    table(OUT/"ledger.csv",ledger())
