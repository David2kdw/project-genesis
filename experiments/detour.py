"""Experiment A7. Tiny graph, identifiable in the limit and hard in finite samples."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from genesis.chain import Chain
from genesis.detour import (best_test, boundary_pair, confidence_interval,
                             count_accuracy, detour, empirical_test)
from genesis.fate import FirstPassage
from genesis.randomness import stream
from genesis.selection import ClosureFamily

from .common import read, table


def distinguish(cfg, out):
    power, check, external = [], [], []
    for eps in cfg["eps"]:
        for slow in (False, True):
            chain = detour(eps, slow)
            f = FirstPassage(chain, ["arrived"])
            k = f.conditioned()
            p = .05 if slow else .5/(1.+eps)
            if (abs(f.eventual()-p) > 1e-12 or abs(k.Q[0,1]/2-eps) > 1e-12
                    or abs(k.Q[1,2]-(1+eps/9 if slow else 2)) > 1e-12):
                raise ArithmeticError("detour calibration failure")
            recovered = ClosureFamily(f, "closed").restore(1.)
            check.append(dict(epsilon=eps, slow=slow, p=p, conditional_detour=k.Q[0,1]/2,
                              raw_detour_rate=chain.Q[0,1], raw_return_rate=chain.Q[1,2],
                              inverse_rate_error=np.max(np.abs(recovered.Q-chain.Q))))
        for n in cfg["sample_sizes"]:
            bound = best_test(n, eps)
            repeats = cfg["test_repeats_per_model"]
            measured = empirical_test(n, eps, stream(cfg["seed"], "test", str(n), str(eps)), repeats)
            power.append(dict(epsilon=eps, n=n, slow_p=.05, fast_p=.5/(1+eps),
                              optimal=bound.accuracy, upper=bound.coupling_upper,
                              absolute_risk_lower=bound.risk_lower,
                              omitted_mass=bound.omitted_probability,
                              empirical=measured, draws_per_model=repeats,
                              se_upper=.5/math.sqrt(2*repeats)))
        for n in cfg["external_sizes"]:
            for a in cfg["detection"]:
                external.append(dict(epsilon=eps, n=n, detection=a,
                                     accuracy=count_accuracy(n, a*.05, a*.5/(1.+eps))))
    table(out/"power.csv", power)
    table(out/"rates.csv", check)
    table(out/"external.csv", external)


def calibration(cfg, out):
    world = Chain.load("configs/world.json")
    base = FirstPassage(world, ["joint"])
    fam = ClosureFamily(base, "closed")
    law = fam.tick_law()
    rows = []
    times = cfg["confidence_times"]
    delta = cfg["familywise_delta"]/len(times)
    for n in cfg["confidence_n"]:
        rng = stream(cfg["seed"], "interval", str(n))
        reps = cfg["confidence_repeats"]
        samples = fam.times(rng, (reps,n), law)
        for d in cfg["confidence_d"]:
            original = fam.restore(d)
            p = FirstPassage(original, ["joint"]).eventual()
            never_close = FirstPassage(original.scale({"window ends": 0}), ["joint"])
            for assumption in ["oracle_tail", "zero_tail"]:
                all_low = np.zeros(reps)
                all_high = np.ones(reps)
                for t in times:
                    truth = 1.-never_close.by(t)
                    limit = truth if assumption == "oracle_tail" else 0.
                    lo, hi = confidence_interval(samples, d, t, limit, delta)
                    all_low = np.maximum(all_low, lo)
                    all_high = np.minimum(all_high, hi)
                    rows.append(_interval_row(d, n, reps, assumption, t, truth, limit, p, lo, hi))
                rows.append(_interval_row(d, n, reps, assumption, "intersection", None, None, p,
                                          all_low, all_high))
        del samples
    table(out/"intervals.csv", rows)


def _interval_row(d, n, reps, assumption, t, truth, limit, p, lo, hi):
    return dict(closure=d, n=n, datasets=reps, assumption=assumption, cap=t,
                true_tail=truth, bound_used=limit, p=p,
                coverage=((lo <= p) & (p <= hi)).mean(),
                empty=(lo > hi).mean(), mean_width=np.maximum(hi-lo, 0.).mean(),
                median_low=np.median(lo), median_high=np.median(hi))


def boundary(cfg, out):
    rows = []
    for n in cfg["boundary_n"]:
        pair = boundary_pair(n)
        c = math.log(pair["cap"])
        def integral(fn):
            def g(t):
                return fn(t, min(t,c))
            # Functions below incorporate the exponential density analytically.
            return (quad(g, 0., c, epsabs=1e-12)[0] +
                    quad(g, c, np.inf, epsabs=1e-12)[0])
        ev = integral(lambda t, v: 2*math.exp(v-2*t))
        ev2 = integral(lambda t, v: 2*math.exp(2*v-2*t))
        ewv = integral(lambda t, v: 2*math.exp(v-t))
        p1 = 1./(2-pair["theta"]*(ewv-2*ev))
        errors = [abs(ev-pair["mean_v"]), abs(ev2-ev**2-pair["variance"]),
                  abs(ewv-2*ev-pair["covariance"]), abs(p1-pair["p1"])]
        if max(errors) > 1e-9:
            raise ArithmeticError("boundary moment check failed")
        rows.append(dict(**pair, quadrature_max_error=max(errors),
                         normalized_risk=pair["risk_lower"]*math.sqrt(n/math.log(n))))
    table(out/"boundary.csv", rows)


def main():
    cfg = read("configs/detour.json")
    out = Path("results/detour")
    distinguish(cfg, out)
    calibration(cfg, out)
    boundary(cfg, out)


if __name__ == "__main__":
    main()
