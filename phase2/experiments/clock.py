"""Expiry records as uncalibrated clocks (notes 43-44)."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import eval_legendre

from ..models.clock import (estimate, group_histogram, groups, history, matched_moment,
                            positions)
from .tables import dump

OUT = Path(__file__).resolve().parents[1]/"results"/"clock"
SEED = 775026
KINDS = ("narrow", "uniform", "exponential", "lomax")
PROBS = np.array([.25, .5, .75, .9, .95, .99])
STEPS = (1, 2, 4, 8, 16, 32, 64, 128)


def sample(kind, rng, n):
    """Gaps of mean one, theoretical quantiles, Gini, and d_r."""
    if kind in ("uniform", "narrow"):
        a = .5 if kind == "narrow" else 1.
        return (rng.uniform(1-a, 1+a, n), 1-a+2*PROBS*a, a/3,
                lambda r: a**(2*r)/(4*r+1))
    if kind == "exponential":
        return (rng.exponential(size=n), -np.log1p(-PROBS), .5, lambda r: 1/(2*r+1))
    if kind == "lomax":
        return (rng.pareto(2., n), (1-PROBS)**(-.5)-1, 2/3, lambda r: 1/(r+1))
    raise ValueError


def no_dates(run):
    """Reconstruct directly from scrambled contacts in a small experiment."""
    rng = np.random.default_rng([SEED, 0, run])
    n, r = 512, 8
    x = np.r_[0., rng.exponential(size=n-1).cumsum()]
    ix = rng.permutation(n)
    y = x[ix]
    T = rng.permutation(np.arange(1., r+1)*12)
    contacts = [np.abs(y[:, None]-y)<duration for duration in T]
    ids = groups(contacts)
    for col in ids.T:
        col[:] = rng.permutation(n)[col]
    hist = group_histogram(ids)
    recovered = positions(contacts)
    # Now reveal the answers.
    c = recovered[np.argsort(ix)]
    lengths = abs(np.diff(c))
    _, true_hist, bypath = next(history(x, T, [r]))
    if bypath is None:
        raise RuntimeError("disconnected in small direct test")
    monotone = np.all(np.diff(c) >= 0) or np.all(np.diff(c) <= 0)
    assert monotone and np.array_equal(hist, true_hist) and np.array_equal(lengths, bypath)
    errors = abs(lengths-np.diff(x))
    return dict(run=run, n=n, r=r, T_min=min(T), T_max=max(T), monotone=int(monotone),
                difference_hist=abs(hist-true_hist).sum(), discrepancy=max(abs(lengths-bypath)),
                hidden=hist[-1], mae=errors.mean(), p90_abs=np.quantile(errors, .90),
                actual_span=x[-1], recovered_span=np.ptp(c))


def simulate(arg):
    run, kind = arg
    n = 131072
    rng = np.random.default_rng([SEED, 1, run, KINDS.index(kind)])
    gaps, truth, gini, d = sample(kind, rng, n-1)
    dates = np.r_[0., gaps.cumsum()]
    observations, quantiles, scores = [], [], []
    for r, hist, clock in history(dates, 24.*np.arange(1, max(STEPS)+1), STEPS):
        G = np.sqrt(np.arange(r+1)/r)
        record = dict(law=kind, run=run, n=n, r=r)
        observations.append(dict(**record, together=hist[-1], d_n=hist[-1]/(n-1), d=d(r),
                                 gini_est=G@hist/(n-1), gini=gini))
        for p, x, y in zip(PROBS, truth, estimate(hist, PROBS), strict=True):
            quantiles.append(dict(**record, p=p, truth=x, estimate=y, error=y-x))
        acc = dict(mae="", p90_abs="", p99_abs="", within_quarter="", span_ratio="")
        if clock is not None:
            e = abs(clock-gaps)
            acc.update(mae=e.mean(), p90_abs=np.quantile(e, .90), p99_abs=np.quantile(e, .99),
                       within_quarter=np.mean(e <= .25), span_ratio=clock.sum()/dates[-1])
        scores.append(dict(**record, connected=int(clock is not None), **acc))
    return observations, quantiles, scores


def paired(run):
    n = 131072
    rng = np.random.default_rng([SEED, 2, run])
    base = 2.*np.arange(n//2)
    echo = np.column_stack((base, base+rng.uniform(.4, .6, n//2))).ravel()
    mixed = np.r_[0., np.cumsum(rng.permutation(np.diff(echo)))]
    iid = np.r_[0., np.cumsum(rng.uniform(.4, .6, n-1)+rng.integers(0, 2, n-1))]
    rows = []
    for label, x in (("echo", echo), ("shuffle", mixed), ("iid", iid)):
        for second in (400.25, 400.75):
            ds = [hist[-1]/(n-1) for r, hist, _ in history(x, [200.75, second], (1, 2))]
            rows.append(dict(run=run, law=label, n=n, T1=200.75, T2=second,
                             d1=ds[0], d2=ds[1], excess=ds[1]-ds[0]**2))
    return rows


def matched():
    """Exact d_r and illustrative quantiles for the laws indistinguishable up to R."""
    moments, tails = [], []
    for R in (1, 2, 4, 8, 16):
        for r in range(R+2):
            q = Fraction(1, 2*r+1)
            a = matched_moment(R, r)
            moments.append(dict(R=R, r=r, exponential=str(q), matched=str(a),
                                excess=str(a-q), decimal_excess=float(a-q)))
        m = 2*R+1

        def H(v):
            z = 2*v-1
            return v+(eval_legendre(m+1, z)-eval_legendre(m-1, z))/(2*(2*m+1))

        for survival in (.5, .1, .01, 1e-4, 1e-6, 1e-8):
            lo = brentq(lambda v: H(v)-survival, 0., 1., xtol=5e-15)
            # Integrate at constant resolution per log interval.
            x, err = quad(lambda t: np.exp(t)/H(np.exp(t)), np.log(lo), 0.,
                          epsabs=1e-9, epsrel=1e-10, limit=128)
            tails.append(dict(R=R, survival=survival, gap_exp=-np.log(survival),
                              gap_alt=x, v=lo, quad_error_est=err,
                              scaled_tail=x*x*survival*m*(m+1)/2))
    return moments, tails


def run(out, workers=1):
    out.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        runs = range(12)
        dump(out, "direct", list(pool.map(no_dates, runs)))
        dump(out, "calendar", [row for sub in pool.map(paired, runs) for row in sub])
        data = list(pool.map(simulate, ((j, k) for k in KINDS for j in runs)))
        for name, batches in zip(("counts", "quantiles", "intervals"), zip(*data), strict=True):
            dump(out, name, [row for sub in batches for row in sub])
    for name, rows in zip(("matches", "tails"), matched(), strict=True):
        dump(out, name, rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    run(args.out, args.workers)
