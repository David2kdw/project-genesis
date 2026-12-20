"""C3a. Poisson alternating renewal control with distinct snapshot times."""
from __future__ import annotations

from math import exp, factorial, sqrt

import numpy as np
from scipy.special import gammainc

from genesis.geometry import Sites
from genesis.profiles import Profile
from genesis.space import Dynamics, simulate
from .common import table


def reference(t,rate,life,relic):
    if not 0<=relic<=life:
        raise ValueError("this finite check assumes 0 <= relic <= life")
    occupied,traces,vacant = 0.,0.,0.
    for j in range(1,max(0,int(t/life))+2):
        x = max(0.,rate*(t-j*life))
        y = max(0.,rate*(t-j*life-relic))
        occupied += gammainc(j,max(0.,rate*(t-(j-1)*life)))-gammainc(j,x)
        traces += gammainc(j,x)-gammainc(j,y)
        vacant += exp(-x)*(x**j-y**j)/factorial(j)
    return occupied,traces,vacant


def check():
    n = 30000
    rate,life,relic,radius = .04,10.,7.,25.
    d = Dynamics(100,rate,0,.1,0.,1,relic=relic)
    sites = Sites(np.tile([radius,0.,0.],(n,1)))
    p = Profile.from_dict(dict(duration=life))
    h = simulate(sites,d,(p,),715590)
    stat = 1/(1+rate*life)
    print(h.totals())
    for t in (5.,10.,15.,25.,40.,60.,100.):
        shot = h.snapshot(t)
        a = reference(t,rate,life,relic)[0]
        active,trace,both = reference(t-radius,rate,life,relic)
        for key,target,limit in (
            ("active",a,1-stat),
            ("received",active,1-stat),
            ("received_after_end",active,1-stat),
            ("relics",trace,stat*rate*relic),
            ("vacant_relic",both,stat*(1-exp(-rate*relic))),
            ("visible",active+both,1-stat*exp(-rate*relic)),
        ):
            estimate = shot[key]/n
            se = sqrt(target*(1-target)/n)
            if not se:
                assert estimate==target
            yield dict(t=t,source_time=t-radius,field=key,stationary=limit,finite=target,
                       observed=estimate,se=se,z=(estimate-target)/se if se else "")


if __name__=="__main__":
    rows = list(check())
    table("results/spatial/renewal.csv",rows)
    print("largest absolute z",max(abs(r["z"] or 0.) for r in rows))
