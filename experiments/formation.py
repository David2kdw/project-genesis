"""F1–3, deterministic calculations and prospective finite-size forecasts."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from math import erfc, sqrt, log
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from .common import read, table
from genesis.conventions import Convention, Binary, critical_local, dilute, fluid, moments
from genesis.formation import entry_by, projected

OUT = Path("results/conventions")
CONFIG = "configs/conventions.json"


def entry_threshold(rule, target, horizon):
    op = Binary.given(rule)
    coarse = np.r_[0., np.geomspace(1.e-12, 1., 481)]
    found = entry_by(op, coarse, horizon, target)
    if not found.any() or found[0] or np.any(found[:-1] & ~found[1:]):
        raise ArithmeticError("entry not bracketed monotonically")
    idx = found.argmax()
    low, high = coarse[idx-1], coarse[idx]
    initial = low, high
    for _ in range(5):
        scan = np.linspace(low, high, 129)
        passed = entry_by(op, scan, horizon, target)
        if passed[0] or not passed[-1] or np.any(passed[:-1] & ~passed[1:]):
            raise ArithmeticError("irregular threshold refinement")
        index = passed.argmax()
        low, high = scan[index-1], scan[index]
    return initial, low, high


def calculate(spec):
    cfg, loc = spec
    rule = replace(Convention(**cfg["rule"]), local=loc)
    initial, low, high = entry_threshold(rule, cfg["thresholds"][0][1], cfg["horizon"])
    bias = (low+high)/2
    rows = []
    checks = []
    for time, y, gain, cov, variance in projected(rule, max(cfg["projection"])):
        if time in (1, 2, 5, 10, 15, 30, 60, 90, 120):
            checks.append(dict(local=loc, t=time, density=y[0], read=y[1],
                               aligned=y[2], inherited=y[3], sensitivity=gain[0],
                               readers=gain[1], var_initial=variance[0],
                               var_tickets=variance[1], var_matching=variance[2],
                               sd=sqrt(variance.sum()), var_w=cov[:, 0, 0].sum(),
                               var_r=cov[:, 1, 1].sum(), joint=cov[:, 0, 1].sum()))
        if time not in cfg["projection"]:
            continue
        for k in cfg["powers"]:
            cap = 1 << k
            def chance(v):
                return erfc(bias*sqrt(cap/(2*v)))
            rows.append(dict(local=loc, capacity=cap, t=time, cutoff=bias,
                             coarse_lower=initial[0], coarse_upper=initial[1],
                             relative_width=(high-low)/bias, total=chance(variance.sum()),
                             initial=chance(variance[0]), no_pairing=chance(variance[:2].sum()),
                             half_capacity=variance.sum()*(.6744897501960817/bias)**2))
    return rows, checks


def symmetric(rule):
    limit = critical_local(rule)
    for local in sorted(set(np.linspace(0, 1, 101).round(10)) | {limit, .585, .595, .605}):
        r = replace(rule, local=local)
        op = Binary.given(r)
        small = max(np.linalg.eigvals(dilute(r)).real)
        if local == 0:
            rate = op.a
            eq = np.array([1., 0., 0., 0.])
            c = 1.
        else:
            rate, eq = op.balanced()
            c = 1. if rate <= 1+1.e-12 else brentq(lambda u: op.balanced(u)[0]-1, 0., 1.)
            if c < 1:
                eq = op.balanced(c)[1]
        y = np.zeros(8)
        y[0] = 1.
        ampl = np.array([1., 1., 0., 0.])
        first = ""
        for t in range(1, 3001):
            if t <= 60:
                ampl = op.odd(y) @ ampl
            y = op.step(y)
            if not first and y[0] >= 1-1.e-14:
                first = t
        z = np.linalg.eigvals(op.odd(eq if local >= limit else np.zeros(4)))
        if abs(rate-small) > 1.e-12 or local < limit and first:
            raise ArithmeticError("symmetric spectral check failed")
        yield dict(local=local, critical=limit, growth=rate, full_check=small,
                   log_time=-1/log(rate) if rate < 1-1.e-12 else "",
                   c=c, normalized_t=eq[1], normalized_d=eq[2], normalized_f=eq[3],
                   at_full=int(local >= limit), odd_radius=np.abs(z).max(),
                   amplification60=ampl[0], first_full=first, balanced3000=y[0])


def pilot(rule):
    """Compare signed moments and explicit assignment. No random paths."""
    op = Binary.given(rule)
    beta = 1.e-6
    census = rule.founders(beta)
    y = np.array([1., 0., beta**2, 0., beta, beta, 0., 0.])
    fair = np.zeros(8)
    fair[0] = 1.
    for t in range(601):
        gap = max(abs(moments(census)-y))
        if gap > 1.e-6:
            raise ArithmeticError("binary reduction inconsistent")
        yield dict(t=t, fair=fair[0], fair_gain=fair[1], n=y[0], t_match=y[1],
                   concordance=y[2], writer=y[4], reader=y[5], z000=census[0,0,0],
                   z111=census[1,1,1], gap=gap)
        census = fluid(rule, census).census
        y, fair = op.step(y), op.step(fair)


def main(workers):
    cfg = read(CONFIG)
    rule = Convention(**cfg["rule"])
    with ProcessPoolExecutor(workers) as pool:
        part = list(pool.map(calculate, ((cfg, x) for x in cfg["locals"])))
    table(OUT/"forecast.csv", (r for group, _ in part for r in group))
    table(OUT/"linear.csv", (r for _, group in part for r in group))
    table(OUT/"symmetric.csv", symmetric(rule))
    table(OUT/"biased.csv", pilot(rule))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    main(parser.parse_args().workers)
