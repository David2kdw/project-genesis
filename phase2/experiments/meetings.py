"""Direct checks of the spatial inheritance calculations. Run from the root."""
from __future__ import annotations

import argparse
from fractions import Fraction as F
from pathlib import Path

import numpy as np

from phase2.experiments.tables import dump
from phase2.models.meetings import C, R0, R1, evolution, first_full, masks, odd

ROOT = Path(__file__).resolve().parents[1]
SEED = 220124052


def offers(n, schedule):
    return sum(int(a.sum()) for a in masks(n, schedule))


def openings():
    # These r lie in the uniform bands of note 10. All starts use the
    # prescribed placements, not a brute-force search for the best date.
    rows = []
    for r, blank, extra in [(0., "double", "diagonal"),
                            (1.3, "joint", "pair"),
                            (3., "joint", "one"),
                            (6.5, "diagonal", "none")]:
        for n in [7, 8, 12, 33, 100]:
            for has_a, plan in [(False, blank), (True, extra)]:
                for d in (5.8, 6., 6.2, None):
                    seed = SEED if d is None else None
                    t = first_full(n, plan, r, 100*n, background=has_a,
                                   seed=seed, fixed=6. if d is None else d)
                    if t is None:
                        raise AssertionError((r, n, plan, d))
                    rows.append(dict(n=n, r=r, background=int(has_a),
                                     schedule=plan, offers=offers(n, plan),
                                     d="iid" if d is None else d, seed=seed,
                                     first_full=t))
    return rows


def matches():
    rows = []
    for n in (12, 20, 28, 36, 44, 68, 100, 124):
        for r in (0., 1.3, 3.):
            for plan in ("same", "both"):
                seq = evolution(n, plan, r, seed=SEED)
                for t, (x, d) in zip(range(2*n+1), seq):
                    rows.append(dict(n=n, r=r, schedule=plan, t=t,
                                     drops=n if t <= 1 else 0,
                                     active=int((x > d).sum()),
                                     full=int((x == C).sum())))
                goal = n*n if plan == "both" else n*n//2
                if not rows[-1]["active"] == rows[-1]["full"] == goal:
                    raise AssertionError((n, r, plan))
    return rows


def waiting():
    rows = []
    for eps in (.7, .4, .1, .01, .0001, 1e-6, 1e-8):
        for n in (12, 32, 64, 100):
            t = first_full(n, "pair", R0 + eps, 200*n, background=True)
            if t is None:
                raise AssertionError((eps, n))
            rows.append(dict(n=n, excess=eps, first_full=t))
    return rows


def cutting(n=100, r=1.3):
    """Remove all local residue on and after each cut. The B offers are at t=0."""
    rows = []
    a0 = odd(n)
    for cut in range(0, 181, 5):
        t_end = 4*n
        seq = evolution(n, "pair", r, background=True, cut=cut)
        for t, (x, d) in zip(range(t_end + 1), seq):
            if t == cut:
                pre = int((x == C).sum())
            if t >= t_end - 1:
                which_b = ~a0 if t % 2 == 0 else a0
                # Count each location once in the final two seasons.
                count = int((x[which_b] == C).sum())
                if t == t_end - 1:
                    first = count
                else:
                    both = first + count
        rows.append(dict(n=n, r=r, cut=cut, full_at_cut=pre, t_last=t_end,
                         places_full_in_B_last_two=both))
    return rows


def exact_window(steps=60):
    """Independent work-only recursion for B on an infinite A background."""
    g = F(27, 20)
    h = 6 - F(712, 345)
    work = {(0, 0): F(4)}
    for _ in range(steps + 1):
        yield work
        incident = {}
        for (i, j), s in work.items():
            for k in ((i+1, j), (i-1, j), (i, j+1), (i, j-1)):
                incident[k] = incident.get(k, 0) + g*s
        work = {k: min(v-h, F(4)) for k, v in incident.items() if v > h}


def unstable():
    n = 17
    a0 = odd(n)
    seq = evolution(n, "one", R1, background=True)
    rows = []
    for t, (gold, (x, d)) in enumerate(zip(exact_window(), seq)):
        b = np.maximum(x - d, 0.)[~a0 if t % 2 == 0 else a0]
        rows.append(dict(t=t, exact_active=len(gold),
                         exact_min=str(min(gold.values())),
                         exact_max=str(max(gold.values())),
                         float_active=np.count_nonzero(b),
                         float_full=np.count_nonzero(b == 4.),
                         float_max=repr(float(b.max()))))
    return rows


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=ROOT/"results"/"meetings")
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for experiment in (openings, matches, waiting, cutting, unstable):
        dump(args.out, experiment.__name__, experiment())


if __name__ == "__main__":
    main()
