"""Exact counts and conservative bounds for the calendar model, T64–67."""
import argparse
from fractions import Fraction
from math import comb, isqrt
from pathlib import Path

from mpmath import mp
import numpy as np

from ..models.farewell import days, bounds, ballot, pair_moments
from .tables import dump

OUT = Path(__file__).resolve().parents[1] / "results" / "farewell"


def census(n: int, m: int, batch: int = 2048):
    day = days(n)
    count = len(day)**m
    if count > 2_000_000:
        raise ValueError("intended for tiny instances")
    tally = dict(n=n, m=m, books=count, splits=0, w=0, w2=0, together=0,
                 any_day=0, every_day=0, one_trade=0, fixed_pair=0, fixed_first=0)
    for start in range(0, count, batch):
        idx = (np.arange(start, min(start+batch, count))[:, None]
               // (len(day)**np.arange(m))) % len(day)
        z = ballot(day[idx], isqrt(n))
        no = z["splits"] == 0
        tally["splits"] += int(z["splits"].sum())
        tally["w"] += int(z["w"].sum())
        tally["w2"] += int((z["w"]**2).sum())
        tally["together"] += int(no.sum())
        for k, event in [("any_day", z["unlocked"] > 0),
                         ("every_day", z["unlocked"] == m),
                         ("one_trade", z["d"] == 1),
                         ("fixed_pair", z["w"] > 0),
                         ("fixed_first", z["first"])]:
            tally[k] += int((no & event).sum())
    return tally


def proof(n: int, m: int):
    # Markov for X−2, Cauchy–Schwarz for W, with an additional comparison
    # to the special trade on the prescribed first day (all cut sizes).
    L, t, x = bounds(n, m)
    ew, eww = pair_moments(n, m)
    wlim = ew*ew/eww
    first = Fraction(sum(comb(n-2, s-1)*(comb(2*s, s)*comb(2*(n-s), n-s))**m
                         for s in range(1, n)), 4*comb(2*n, n)**m)
    return dict(n=n, m=m, L=float(L), together_upper=float(t), splits=float(x),
                ew=float(ew), ew2=float(eww), band_any_lower=float(wlim),
                one_day_upper=float(first), rescue_lower=float(max(0, wlim-x)),
                date_matters_lower=float(max(0, wlim-x-first)))


@mp.workdps(60)
def billion(m: int):
    """Keep both Wallis endpoints; all small tail bounds reported on log scale."""
    n = mp.mpf(10**9)
    a = n*mp.log(2) + m*mp.log(2/mp.sqrt(mp.pi*(n+mp.mpf(".5"))))
    b = n*mp.log(2) + m*mp.log(2/mp.sqrt(mp.pi*n))
    g = mp.exp(m/(2*n)) / mp.sqrt(1-4*m/(3*n))
    # Central range yet outside 0.499–0.501.
    far = b + m/(2*n) + mp.log(2)/2 - (n/4-2*mp.mpf(m)/3)*mp.mpf(".002")**2
    def h(p):
        return -p*mp.log(p)-(1-p)*mp.log1p(-p)
    def tail(signed):
        edges = (1, n/1000, n/10, n/(5 if signed else 4))
        terms = []
        for r, u in zip(edges, edges[1:]):
            p = (n/(2*n-1) if r == 1 else mp.sqrt((n+mp.mpf(".5"))/(mp.pi*r*(n-r))))
            terms.append(n*h(u/n) + (u*mp.log(2) if signed else 0)
                         + (m-2*signed)*mp.log(p))
        return (max(terms) + mp.log(3*(m*(m-1)//2 if signed else 2))) / mp.log(10)
    return dict(n=int(n), m=m, lower_L=float(mp.exp(a)), upper_L=float(mp.exp(b)),
                no_bound=float(2*mp.exp(-a)), g=float(g), mid_bound=float(mp.exp(b)*g/2),
                tails_log10=float(tail(0)), distance_log10=float(tail(1)),
                far_mid_log10=float(far/mp.log(10)))


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    dump(out, "census", [census(n, m) for n, m in (
        (2, 6), (3, 3), (3, 4), (4, 2), (4, 3), (5, 2), (6, 2))])
    dump(out, "moments", [proof(n, m) for n, m in (
        (4, 3), (10, 7), (20, 11), (50, 20), (100, 30), (100, 31),
        (100, 32), (100, 33), (100, 100), (132, 40))])
    dump(out, "billion", [billion(m) for m in (67684531, 67684532)])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUT)
    run(p.parse_args().out)
