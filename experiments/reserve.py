"""E1. Reserve scaling, first passage and the cost of maximizing mean work per cycle."""
from __future__ import annotations

from itertools import product
from math import cosh,log,sqrt
from pathlib import Path

import numpy as np

from genesis.reserve import Cycle,ideal,renyi,tilt
from genesis.reserve_exact import Ladder,ln_fraction
from .common import table

OUT = Path("results/reserve")
PROBABILITIES = ("0.60","0.75","0.83","0.95")
UNIT = .5*log(2)
LOAD = UNIT-log(cosh(2*UNIT))


def grid():
    for p,f in product((.6,.75,.90,.98),(.2,.5,.8)):
        law = np.array([p,1-p])
        maximum = renyi(law,1)
        h = f*maximum
        theta,best = ideal(law,h)
        for alpha in [0.,.1,.2,.3,.4,.5,.6,.7,.8,.9,1.,1/(1+theta)]:
            q = tilt(law,alpha)
            cycle = Cycle(law,q,h)
            z = cycle.exponent
            if z>theta+1.e-9 or abs(h-renyi(law,1/(1+theta)))>1.e-12:
                raise ArithmeticError("optimal rate or entropy inconsistent")
            mode = "mean" if alpha==1 else "optimal" if alpha==1/(1+theta) else "grid"
            yield dict(p=p,fraction=f,load=h,max_work=maximum,mode=mode,order=alpha,
                       setting=q[0],work=cycle.value()+h,net=cycle.value(),variance=cycle.variance,
                       debt=cycle.cushion,rate=z,best_rate=theta,best_setting=best[0],
                       residual=abs(cycle.value(z)) if z>0 else "")


def ladder():
    for prob in PROBABILITIES:
        p = float(prob)
        cycle = Cycle([p,1-p],[.8,.2],LOAD)
        rate = cycle.exponent*UNIT if p>.75 else 0.
        mu = 4*p-3
        for n in (2,5,8,16,24,32,40,48,64,128,256,512,1024,2048,4096,8192,16384):
            lab = Ladder(n,prob)
            mean = lab.full_mean()
            lmean = ln_fraction(mean)
            if p<.75:
                kind,scale,goal = "linear",float(mean/n),-1/mu
            elif p==.75:
                kind,scale,goal = "quadratic",float(mean/(n*n)),1/3
            else:
                kind,scale,goal = "exponential",lmean/n,rate
            row = dict(p=p,units=n,capacity=n*UNIT,unit_drift=mu,unit_rate=rate,
                       regime=kind,log_mean=lmean,mean=float(mean) if lmean<680. else "",
                       scaled=scale,limit=goal,gap=scale-goal,
                       log_prefactor=lmean-n*rate if rate>0 else "",
                       matrix="",matrix_error="",residual="",other_rational="")
            if n<=256:
                mat = np.eye(n+1)-lab.transition()
                try:
                    times = np.linalg.solve(mat,np.ones(n+1))
                except np.linalg.LinAlgError:
                    times = np.full(n+1,np.nan)
                if np.isfinite(times).all():
                    row.update(matrix=times[-1],matrix_error=times[-1]/float(mean)-1,
                               residual=abs(mat@times-1).max())
                ref = lab.reward(np.ones(n+1,dtype=int).tolist())[-1]
                if ref!=mean:
                    raise ArithmeticError("integer recurrences disagree")
                row["other_rational"]=1
            yield row


def checks():
    for i,(p,n) in enumerate((p,n) for p,n in product(PROBABILITIES,(2,5,8))
                             if p!="0.95" or n<=5):
        lab = Ladder(n,p)
        q = lab.transition()
        exact,second = lab.moments()
        mu = float(exact[-1])
        variance = float(second[-1]-exact[-1]**2)
        mat = np.eye(n+1)-q
        val = np.linalg.solve(mat,np.ones(n+1))
        val2 = np.linalg.solve(mat,2*val-1)
        seed = 65610000+i
        times = lab.sampled(np.random.default_rng(seed),32768)
        se = sqrt(variance/len(times))
        base = dict(p=p,units=n,seed=seed,n=len(times),mean=times.mean(),target=mu,
                    se=times.std(ddof=1)/sqrt(len(times)),theoretical_se=se,z=(times.mean()-mu)/se,
                    variance=variance,empirical_variance=times.var(ddof=1),max=int(times.max()),
                    exact_mean=str(exact[-1]),exact_second=str(second[-1]),
                    matrix_gap=abs(val[-1]/mu-1),matrix_second_gap=abs(val2[-1]/float(second[-1])-1))
        for scale in (.5,1.,2.,4.,8.):
            t = int(scale*mu)
            y = np.linalg.matrix_power(q,t)[-1].sum()
            observed = (times>t).mean()
            sd = sqrt(y*(1-y)/len(times))
            yield dict(**base,scale=scale,t=t,survival=observed,probability=y,
                       probability_se=sd,survival_z=(observed-y)/sd if sd>0 else "")


if __name__=="__main__":
    table(OUT/"ideal.csv",grid())
    table(OUT/"ladder.csv",ladder())
    table(OUT/"samples.csv",checks())
