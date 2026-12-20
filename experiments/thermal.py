"""E3. Finite paths, operating costs and time-normalized work."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from math import log,sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

from genesis.reserve import Cycle,ideal,renyi,tilt
from genesis.thermal import action,expansion,interpolate,optimum,scan

from .common import table

OUT=Path("results/thermal")
LAWS=dict(binary=(.9,.1),ternary=(.75,.2,.05),four=(.97,.01,.01,.01))
OTHER=dict(five=(.92,.02,.02,.02,.02),mixed=(.43,.30,.16,.08,.03),
           rare=(.84,.09,.05,.019,.001))
Z=(0.,.5,2.)
M=[2**i for i in range(1,10)]
BASE=(.2,.5,.8)
FEES=(.1,.03,.01,.003,.001)


def scalar_check(p,z):
    def score(y):
        return -Cycle.finite(p,[[y,1-y]],.01).value(z)-.01
    return minimize_scalar(score,method="bounded",bounds=(.5,p[0]),
                           options={"xatol":1.e-13})


def distances(name,p,z,m):
    schedule=optimum(p,m-1,z)
    a,b=schedule.path[[0,-1]]
    top=renyi(p,1/(1+z))
    v0,v1=expansion(p,z)
    paths=[interpolate(a,b,m,mode=mode) for mode in ("linear","fisher")]
    linear,fisher=[action(path,z)[0] for path in paths]
    if schedule.loss>min(linear,fisher)+1.e-12:
        raise ArithmeticError("optimized loss exceeded interpolated cost")
    lam=.015
    work=schedule.cycle(lam).value(z)+lam
    step=schedule.distances
    if abs(schedule.work-work)>1.e-10:
        raise ArithmeticError("negative exponential factorization failed")
    if m==2 and len(p)==2:
        test=scalar_check(p,z)
        if not test.success or abs(schedule.work+test.fun)>2.e-11:
            raise ArithmeticError("separate scalar minimization failed")
        ratio=abs(test.x-schedule.path[1,0])
    else:
        ratio=""
    bias=m*(m*schedule.loss-v0)
    return dict(law=name,z=z,m=m,ideal=top,work=work,optimal=schedule.loss,
                linear=linear,fisher=fisher,excess=fisher-schedule.loss,
                fraction=(fisher-schedule.loss)/fisher,
                leading=v0,second=v1,scaled=m*schedule.loss,corrected=bias,
                third=m*(bias-v1),spread=np.ptp(step)/step.mean(),
                initial=schedule.path[1,0],direct_error=abs(work-schedule.work),
                scalar_error=ratio,residual=schedule.residual,iterations=schedule.iterations)


def path_checks():
    for name,p in {**LAWS,**OTHER}.items():
        for z,m in product(Z,M):
            yield distances(name,p,z,m)


def starts():
    for j,(name,p) in enumerate({**LAWS,**OTHER}.items()):
        for z,n in product((0.,1.e-10,.5,2.),(1,5,19)):
            target=optimum(p,n,z)
            for rep in range(3):
                seed=9640000+10000*j+int(10*z)*100+5*n+rep
                rng=np.random.default_rng(seed)
                initial=rng.dirichlet(np.full(len(p),2.5),size=n)
                other=optimum(p,n,z,initial=initial,maxiter=160)
                gap=np.max(abs(target.path-other.path))
                error=abs(target.loss-other.loss)
                if gap>5.e-8 or error>1.e-11:
                    raise ArithmeticError("schedules disagree")
                yield dict(law=name,z=z,contacts=n,rep=rep,seed=seed,
                           iterations=other.iterations,loss_error=error,
                           path_error=gap,residual=other.residual)


def rate_estimate(p,z):
    a=1/(1+z)
    q=tilt(p,a)
    g=(q@np.log(np.array(p)*len(p))-renyi(p,a))/(a-1)
    # dD_{1/(1+z)}/dz is -a^2 times the derivative in the Rényi order.
    return -a*a*g


def solve(job):
    name,f,g=job
    p=LAWS[name]
    i=renyi(p,1.)
    h,fee=i*f,i*g
    rows=scan(p,h,fee)
    first=max(rows,key=lambda r:r.net)
    speed=max(rows,key=lambda r:r.power)
    best=max(rows,key=lambda r:r.rate)
    possible=best.rate>0
    rate=best.rate
    ceiling=renyi(p,1/(1+rate))
    ideal_rate,_=ideal(p,h)
    a0,b0=expansion(p,0.)
    a1,_=expansion(p,ideal_rate)
    mean_cycle=first.mean.cycle(first.load)
    output=[]
    for r in rows:
        j=r.mean.contacts
        z=r.rate
        obj=r.exponent
        if obj:
            law=obj.path.copy()
            law[0]=p
            true_work=i-action(law)[0]
            penalty=obj.loss
            if (true_work-r.load< -1.e-11 or true_work>r.mean.work+1.e-11 or
                    abs(obj.work-r.load)>1.e-11):
                raise ArithmeticError("impossible optimized net mean or crossing")
        output.append(dict(law=name,base=f,fee=g,j=j,load=r.load,
                           work=r.mean.work,net=r.net,power=r.power,rate=z,
                           risk_net=true_work-r.load if obj else "",
                           first=r.mean.path[1,0],risk_first=obj.path[1,0] if obj else "",
                           loss=r.mean.loss,risk_loss=penalty if obj else "",
                           residual=max(r.mean.residual,obj.residual if obj else 0),
                           best_net=int(r is first),
                           best_power=int(r is speed),best_rate=int(possible and r is best)))
    if possible:
        cycle=best.exponent.cycle(best.load)
        risk_net=cycle.value()
        if abs(cycle.exponent-best.rate)>1.e-9:
            raise ArithmeticError("direct tilted work root disagrees")
        debts=cycle.cushion
    else:
        risk_net=debts=""
    stop=len(rows)+1
    bound=h+stop*fee
    margin=min(first.net-(i-bound),speed.power-(i-bound)/(stop+1),bound-ceiling)
    if margin<=1.e-12:
        raise ArithmeticError("integer cutoff too close to tie")
    summary=dict(law=name,base=f,fee=g,h0=h,g=fee,ceiling=i,rate_free=ideal_rate,
                 max_net=first.net,j_net=first.mean.contacts,mean_rate=mean_cycle.exponent,
                 max_power=speed.power,j_power=speed.mean.contacts,
                 max_rate=best.rate,j_rate=best.mean.contacts if possible else "",
                 risk_net=risk_net,risk_cushion=debts,
                 mean_cushion=mean_cycle.cushion,
                 net_prediction=i-h-2*sqrt(a0*fee)+(1-b0/a0)*fee,
                 m_prediction=sqrt(a0/fee),m_risk_prediction=sqrt(a1/fee),
                 rate_prediction=ideal_rate+2*sqrt(a1*fee)/rate_estimate(p,ideal_rate),
                 final=stop-1,net_margin=first.net-(i-bound),
                 power_margin=speed.power-(i-bound)/(stop+1),risk_margin=bound-ceiling)
    return summary,output


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    table(OUT/"paths.csv",path_checks())
    table(OUT/"starts.csv",starts())
    with ProcessPoolExecutor(args.workers) as pool:
        results,parts=zip(*pool.map(solve,product(LAWS,BASE,FEES)))
    table(OUT/"operating.csv",results)
    table(OUT/"scans.csv",(row for part in parts for row in part))
