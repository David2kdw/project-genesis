"""Tabulate stationary, switching and census checks for F4."""
from __future__ import annotations

from dataclasses import replace
from itertools import product

import numpy as np

from .common import table
from .mark_forks import OUT
from genesis.conventions import Binary, Convention, critical_local, fluid, moments
from genesis.maintenance import states, minimum, crossing_density, reconstruct, jacobian
from genesis.offers import census_update, update, critical_loss, Score


def diagram():
    for error in (1.e-6, .0003, .003, .01, .02):
        rule = Convention(change=error)
        low, high = minimum(rule), critical_local(rule)
        junction = crossing_density(rule)
        unique = np.unique(np.r_[low, low+1.e-6, .014, .60732, high-1.e-6, high,
                                 np.linspace(0,1,201), .61, .65])
        for local in unique:
            law = replace(rule, local=float(local))
            for name,root,y in states(law, junction):
                z = reconstruct(law, y)
                if z.min()<-1.e-12 or abs(moments(z)-y).max()>1.e-11:
                    raise ArithmeticError("unphysical census")
                test = fluid(law, z)
                e = abs(test.census-z).max()
                if e>1.e-11:
                    raise ArithmeticError("not fixed under the original rule")
                side = name in ("edge", "full", "balanced")
                J = jacobian(root.op,y,capped=side)
                eig = np.linalg.eigvals(J)
                work = (.8*(.5+.45*root.t-.65))
                yield dict(error=error, local=local, branch=name, minimum=low,
                           threshold=high, junction=junction, occupancy=y[0], match=root.t,
                           wr=y[2]/y[0], writer=y[4]/y[0], reader=y[5]/y[0],
                           triple=z[0,0,0], work_per_active=work, acceptance=root.c,
                           viable=test.viable, per_active=test.viable/y[0], side=int(side),
                           largest_modulus=max(abs(eig)), max_real=max(eig.real),
                           det=np.linalg.det(np.eye(8)-J), residual=e)


def remove():
    rule = Convention()
    _,_,y = next(states(rule))
    origin = reconstruct(rule,y)
    for arm, changes in (("keep",{}), ("none",{"local":0.}), ("low",{"local":.01}),
                         ("small",{"local":.02}), ("priority",{"shuffle":True}),
                         ("collision",{"service":"collision"})):
        law = replace(rule,local=changes.get("local",rule.local))
        z = origin.copy()
        for t in range(1201):
            if t in (0,1,10,50,120,300,600,1200) or t%20==0:
                s = moments(z)
                yield dict(arm=arm,t=t,density=s[0],writer=s[4]/s[0],reader=s[5]/s[0],
                           match=s[1]/s[0],aligned=max(z[0,0,0],z[1,1,1]))
            z = census_update(law,z,changes.get("service","matching"),
                              shuffle=changes.get("shuffle",False))


def random_checks():
    rng = np.random.default_rng(128729)
    for error,service in product([1.e-4,.003,.01,.02],["collision","reciprocal"]):
        law = Convention(change=error)
        high = critical_local(law)
        for theta in [0.,.25,.95,1.]:
            rule = replace(law,local=theta*high)
            op = Binary.given(rule)
            s = Score.given(rule)
            diffs = []
            for i in range(256):
                z = (rng.dirichlet(np.full(12,.1))*10**rng.uniform(-5,0)).reshape(rule.size)
                old = moments(z)
                result = moments(census_update(rule,z,service))
                res = max(abs(np.array(update(op,old,service))-result))
                gap = (s.value(old)-s.value(result))/old[0]**2
                diffs.append((res,gap))
            maximum,minimum_gap = max(x for x,_ in diffs),min(y for _,y in diffs)
            if maximum>1.e-12 or minimum_gap<=0.:
                raise ArithmeticError("score check failed")
            yield dict(error=error,placement=service,theta=theta,local=theta*high,
                       cases=len(diffs),error_bound=maximum,minimum_scaled_gap=minimum_gap,
                       critical_loss=critical_loss(rule,service))


if __name__=="__main__":
    table(OUT/"steady.csv", diagram())
    table(OUT/"remove.csv", remove())
    table(OUT/"descent.csv",random_checks())
