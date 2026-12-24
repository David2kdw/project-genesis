"""Which histories can be prescribed in advance? Small tables for derivations 14-16."""
from __future__ import annotations

import argparse
from fractions import Fraction
from math import fsum, log, log2, sqrt
from pathlib import Path

import numpy as np

from phase2.experiments.tables import dump
from phase2.models.wills import (B, M, W, LAMBDA, budget, chance, cost_gap, cover,
                                 finite_comparison, finite_weather, private_chances, sky)

ROOT = Path(__file__).resolve().parents[1]
SEED = 220124081
FORECASTS = ('.501', '.51', '.55', '.75', '.9')


def hardware():
    return [dict(units=w, max_correct=cover(M, w), gap_bits=cost_gap(w))
            for w in range(1, B+1)]


def menus():
    rows = []
    for m in (1, 256, 469, 470, 511, 512, 513, 558, 559, 1003, 1004, 1023, 1024):
        total, parts, pooled, w = budget(m)
        rows.append(dict(allowed=m, solo_coverage=total, allocation='+'.join(map(str, parts)),
                         pooled_packet=w, pooled_coverage=float(pooled),
                         solo_p_strictly_above=str(Fraction(M, total)),
                         pooled_p_strictly_above=str(M/pooled)))
    return rows


def skies():
    rows = []
    for x in FORECASTS:
        p = float(x)
        for j in (1, 2, 5, 10, 20, 25, 50, 100, 250, 500, 1000, 2500, 4096, None):
            point = sky(p, j)
            g = point.growth
            rows.append(dict(p=p, skies=j or 'private',
                             log10_late=point.log_late/log(10.) if j else '',
                             g_bits=g, fraction_of_private=g/log2(2*p),
                             every_path_score_max=g/LAMBDA, block_entropy_min=10-g/LAMBDA,
                             period_strictly_above=log2(M/W)/g,
                             wait_cost_limit=W*(2.**(1.-g)-1.)))
    return rows


def longrun():
    rows = []
    for p in FORECASTS:
        for shared in (False, True):
            s = chance(p, shared)
            row = dict(p=float(p), skies=1 if shared else 'private', period=s.period,
                       net_nats=float(s.net), uniform_lower=float(s.lower),
                       uniform_upper=float(s.upper), uniform_solve='', phase_0='', phase_1='')
            if not shared:
                a = private_chances(float(p), s.period)
                mean = fsum(a)/s.period
                if not float(s.lower) < mean < float(s.upper):
                    raise AssertionError("Independent fixed point outside analytic bounds")
                row.update(uniform_solve=mean, phase_0=a[0], phase_1=a[1])
            rows.append(row)
    return rows


def finite():
    s = finite_comparison()
    return [dict(p=.51, period=225, cycles=10, start=10**6, cap=10**7,
                 max_factor=float(s.max_factor), variance=float(s.normalized_variance),
                 loss_to_cap_max=float(s.cap_hit_upper),
                 no_cap_extinction_max=float(s.no_cap_extinction_upper),
                 private_lower=float(1-s.cap_hit_upper-s.no_cap_extinction_upper),
                 common_upper=float(s.shared_tenth_power)**.1)]


def temporary():
    """Finite survival, NOT the probability of permanent survival. Common weather only."""
    rows = []
    for n, count, periods in ((225, 32768, (1, 5, 10)), (22232, 8192, (1, 3))):
        for cycles in periods:
            for phase in (0, 1):
                # Same elapsed time and same sample of dates for the pair.
                seed = SEED + n*100 + cycles
                u = finite_weather(.51, n, n*cycles, phase, count, seed)
                q05, q50, q95 = np.quantile(u, [.05, .5, .95])
                rows.append(dict(p=.51, skies=1, period=n, horizon=n*cycles, phase=phase,
                                 weather_draws=count, seed=seed, mean=u.mean(),
                                 mc_se=u.std(ddof=1)/sqrt(count), q05=q05, q50=q50, q95=q95))
    return rows


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=ROOT/"results"/"wills")
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for exp in (hardware, menus, skies, longrun, finite, temporary):
        dump(args.out, exp.__name__, exp())


if __name__ == "__main__":
    main()
