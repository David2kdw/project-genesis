"""How long can a better clock make local prediction pay? Reproduce results/front."""
from __future__ import annotations

import argparse
from fractions import Fraction
from pathlib import Path

import numpy as np

from ..models.front import after, bargain, values
from ..models.spread import average, check_by_points, straight, survival
from .tables import dump

OUT = Path(__file__).resolve().parents[1] / "results" / "front"
HORIZONS = (8, 13, 16, 32, 64, 128, 256, None)
CROSSINGS = (8, 12, 13, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384)
SITES = (.001, .01, .03, .1, .12, .15, .17, .2, .25, .4, .5, 1., 2., 4., 10.)
SPACING = sorted(set(SITES) | {round(10**(j/12), 14) for j in range(-72, 37)})
CASES = [(1.e-6, 32, None), (.01, 32, None), (.15, 32, 64),
         (.2, 32, 64), (1., 32, None), (4., 32, 64), (.4, 16, 13),
         (.1, 48, 64), (.2, 96, 32), (.01, 32, 0)]
SEED = 48218


def label(h):
    return "all" if h is None else h


def schedule(out):
    rows = []
    for m, fee in [(1, 4), (4, 4), (16, 0), (16, 2), (16, 4), (16, 8), (64, 4)]:
        for n, v in enumerate(values(48, m, fee)):
            a = after(m, n)
            rows.append(dict(m=m, fee=fee, days=n,
                             next_gain=float(a.extra), gross=float(v.gross),
                             informed=float(v.informed), surprised=float(v.surprised),
                             unique_full=float(a.unique), unique_blind=float(v.learned),
                             kept_full=float(a.retained), kept_blind=float(v.kept),
                             late_if_full=float(a.late_loss)))
    dump(out, "local", rows)
    dump(out, "end", [dict(h=h, before=str(bargain(h)[0]), after=str(bargain(h)[1]),
                            risk=float(bargain(h)[1])) for h in range(21)])


def scores(tails, windows, unlimited):
    z = tails.shape[0]
    informed = [w.informed for w in windows[:z+1]]
    result = dict(days=tails.sum(axis=0), any_mix=tails[0],
                  worth=average(np.array(informed) > 0, tails),
                  informed=average(informed, tails))
    result["loss_vs_old"] = .5*result["days"] - result["informed"]
    if unlimited:
        for name in ("surprised", "learned", "kept"):
            result[name] = average([getattr(w, name) for w in windows[:z+1]], tails)
        result["opened"] = average([1.-.5**n for n in range(z+1)], tails)
    return result


def fields(out, windows):
    rows, check = [], []
    for z in CROSSINGS:
        ds = SPACING if z == 32 else SITES
        line = straight(z)
        rows.append(dict(days_across=z, density="line", horizon="all",
                         **scores(line, windows, True)))
        for h in HORIZONS if z == 32 else (64, None):
            t = survival(ds, z, h)
            other = survival(ds, z, h, order=80, tail=64.)
            all_scores = scores(t, windows, h is None)
            alternate = scores(other, windows, h is None)
            check.append(dict(days_across=z, horizon=label(h), densities=len(ds),
                              max_tail_diff=abs(t-other).max(),
                              max_phi_diff=abs(all_scores["informed"]-alternate["informed"]).max(),
                              min_mass=np.min(-np.diff(np.vstack((np.ones(len(ds)), t,
                                                                 np.zeros(len(ds)))), axis=0))))
            for i, d in enumerate(ds):
                rows.append(dict(days_across=z, density=d, horizon=label(h),
                                 **{k: v[i] for k, v in all_scores.items()}))
    dump(out, "weather", rows)
    dump(out, "precision", check)


def direct(out, windows):
    rows = []
    for i, (density, z, h) in enumerate(CASES):
        seed = SEED+i
        hist, cens = check_by_points(density, z, h, n=100_000, seed=seed)
        samples = np.cumsum(hist[:0:-1])[::-1]/hist.sum()
        target = survival([density], z, h)[:, 0]
        pay = [w.informed for w in windows[:z+1]]
        rows.append(dict(density=density, days_across=z, horizon=label(h), seed=seed,
                         n=hist.sum(), possible_truncation=cens,
                         max_cdf_diff=abs(samples-target).max(),
                         estimated_days=samples.sum(), expected_days=target.sum(),
                         estimated_phi=average(pay, samples), expected_phi=average(pay, target)))
    dump(out, "check", rows)


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    schedule(out)
    windows = values(max(CROSSINGS), 16, Fraction(4))
    fields(out, windows)
    direct(out, windows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUT)
    run(p.parse_args().out)
