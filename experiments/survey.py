"""C2. Primary targets, cadence dependence and a finite scheduling game."""
from __future__ import annotations

from itertools import combinations
from math import log
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from genesis.survey import cadence_all, iid_upper, invert_null, schedule_value, zero
from .common import table

# Price et al., arXiv:1906.07750v3 Table 3 and section 5.3.
# Each row specifies unique primaries, total cadences, reported upper fraction.
BANDS = {"GBT_L": (882,1013,.0045),
         "GBT_S": (1005,1076,.0037),
         "Parkes_10cm": (189,966,.020)}
N = BANDS["GBT_L"][0]


def allocation(n, total, efficiency, balanced):
    if balanced:
        r,more = divmod(total,n)
        counts = [(n-more,r),(more,r+1)]
    else:
        counts = [(n-1,1),(1,total-n+1)]
    return [(m,1-(1-efficiency)**k) for m,k in counts if m]


def limits():
    for band,(n,total,quoted) in BANDS.items():
        for efficiency in ([.5,.127] if band=="GBT_L" else [.5]):
            even = allocation(n,total,efficiency,True)
            lumped = allocation(n,total,efficiency,False)
            yield dict(band=band,stars=n,cadences=total,reported=quoted,eff=efficiency,
                       iid=iid_upper(n,efficiency),poisson=-log(.05)/(efficiency*n),
                       null_at_reported=zero([(n,efficiency)],quoted),
                       balanced=invert_null(lambda f:zero(even,f)),
                       concentrated=invert_null(lambda f:zero(lumped,f)))


def temporal():
    for d in (.05,.1,.25,.5,.8,.95):
        for tau in np.logspace(-1,3,41):
            for rule,q in cadence_all(d,tau).items():
                yield dict(duty=d,tau=tau,rule=rule,eligible=q,efficiency=.5*q,
                           upper=iid_upper(N,.5*q))


def schedules(m,k):
    return np.array(list(combinations(range(m),k)),dtype=int)


def payoff(slots,lit,k):
    """Each schedule column vs each possible hidden hit pattern row."""
    patterns = schedules(slots,lit)
    available = np.zeros((len(patterns),slots),bool)
    available[np.arange(len(patterns))[:,None],patterns] = True
    return available[:,schedules(slots,k)].all(axis=2).astype(float)


def solve_game(slots,lit,k):
    # Maximize v subject to all expected payoffs at least v.
    A = payoff(slots,lit,k)
    rows,cols = A.shape
    obj = np.r_[np.zeros(cols),-1.]
    result = linprog(obj,A_ub=np.column_stack((-A,np.ones(rows))),
                     b_ub=np.zeros(rows),A_eq=[np.r_[np.ones(cols),0]],
                     b_eq=[1],bounds=(0,1),method="highs")
    if not result.success:
        raise ArithmeticError(result.message)
    return -float(result.fun),float((A@result.x[:-1]).min())


def small_games():
    for slots in range(4,11):
        for k in range(1,5):
            for lit in range(slots+1):
                value,feasible = solve_game(slots,lit,k)
                analytic = schedule_value(slots,lit,k)
                yield dict(slots=slots,lit=lit,k=k,value=analytic,
                           lp=value,achieved=feasible,error=max(abs(value-analytic),
                                                               abs(feasible-analytic)))


def shared(slots=30,k=3):
    # For a particular schedule, integrate over independently drawn phases.
    times = schedules(slots,k)
    offsets = (times[:,:,None]-np.arange(slots)[None,None,:])%slots
    for lit in range(slots+1):
        phases = (offsets<lit).all(axis=1).sum(axis=1)
        freq = np.bincount(phases,minlength=slots+1)
        value = schedule_value(slots,lit,k)
        efficiency = .5*np.arange(slots+1)/slots
        assert abs(value - phases.mean()/slots)<1e-14

        def common_null(f):
            return (freq @ (1-f*efficiency)**N)/len(times)

        yield dict(slots=slots,lit=lit,k=k,schedules=len(times),
                   mean_hit=value,blind=freq[0]/len(times),
                   min_hit=phases.min()/slots,max_hit=phases.max()/slots,
                   null_iid=zero([(N,.5*value)],1),null_shared=common_null(1),
                   upper_iid=iid_upper(N,.5*value),upper_shared=invert_null(common_null))


def main():
    out = Path("results/survey")
    table(out/"benchmark.csv",limits())
    table(out/"markov.csv",temporal())
    table(out/"schedules.csv",shared())
    checks = list(small_games())
    table(out/"games.csv",checks)
    print(len(checks),"games, max abs error",max(r["error"] for r in checks))


if __name__ == "__main__":
    main()
