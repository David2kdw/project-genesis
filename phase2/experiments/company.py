"""Four clocks, derivations 83–85."""
from argparse import ArgumentParser
from itertools import combinations, product
from math import sqrt
from pathlib import Path

import numpy as np

from ..models.company import Port
from .tables import dump

OUT = Path(__file__).resolve().parents[1]/"results"/"company"
SEED = 1993995


def audit():
    results = []

    def check(port, key, observed, expected):
        if expected != observed:
            raise ArithmeticError((port, key, observed, expected))
        results.append((key, observed))

    for u in ((1, 2), (1, 3)):
        p = Port(5, u=u)
        for k in range(1, 5):
            for group in combinations(range(4), k):
                for h in range(2*p.d+p.b+1):
                    target = 1+max(p.d if k >= 2 else 0, p.size-1-h)
                    check(p, "fixed", p.flow([0]*h, ships=group), k*target)
        for word in product((1, 2, 3), repeat=7):
            check(p, "all7", p.flow(word), list(p.track(word))[-1])
        for word in product((1, 2), repeat=10):
            gifts = tuple(i % 2 for i in range(10))
            check(p, "help10", p.flow(word, gifts), p.aid(word, gifts))

    rng = np.random.default_rng(SEED)
    for _ in range(256):
        d = int(rng.integers(5, 24))
        b = int(rng.integers(4, d))
        u = tuple(sorted(map(int, rng.choice(np.arange(1, b), size=2, replace=False))))
        p = Port(d, b, u)
        h = int(rng.integers(d+b, 4*d+b+1))
        word = list(map(int, rng.integers(1, 4, size=h)))
        gifts = list(map(int, rng.integers(0, 3, size=h)))
        check(p, "varied", p.flow(word), list(p.track(word))[-1])
        check(p, "varied_help", p.flow(word, gifts), p.aid(word, gifts))

    for case in sorted({k for k, _ in results}):
        scores = [n for k, n in results if k == case]
        yield dict(case=case, checked=len(scores), low=min(scores), high=max(scores),
                   total=sum(scores), different=0)


def histories():
    for d in (5, 995, 9995):
        for u in ((1, 2), (1, 3)):
            p = Port(d, u=u)
            for label, initial in (("constant", (1,)), ("alternate", (1, 2))):
                word = (initial*(3*d+p.b+1))[:3*d+p.b]
                scores = list(p.track(word))
                for t in (0, 1, p.b, p.b+1, d+p.b, 2*d+p.b-2, 2*d+p.b-1, 3*d+p.b):
                    row = dict(d=d, b=p.b, u1=u[0], u2=u[1], word=label, year=t,
                               full=4*p.size, none=scores[t])
                    for cnt in (1, 2):
                        row[f"gift{cnt}"] = p.aid(word[:t], [cnt]*t)
                    yield row


def rain(batch=4096):
    """Run the actual lower policy on the D travelling groups of four.
    Labels move with their teachers. Entries outside these 4D positions
    receive the other draws but never feed back into the lower roster.
    """
    for d in (15, 95, 995):
        p = Port(d)
        rng = np.random.default_rng(np.random.SeedSequence([SEED, d]))
        # Burn-in ends after 20 rotations of all cohorts. Start G and
        # all 4D positions occupied, ignore the redundant first b high slots.
        rounds = 20
        active = np.ones((2, batch, 4*d), dtype=bool)
        trials = np.arange(batch)
        total = 4*p.size
        # F_s compares word[s+1], word[s+2]: consecutive iid fair draws.
        prev = None
        for t in range(1, rounds*d+p.b+1):
            if t >= p.b:
                now = rng.integers(1, 3, size=batch, dtype=np.int8)
                if prev is not None:
                    r = (t-p.b-1) % d
                    active[:, (prev == 2) & (now == 1), 4*r:4*r+4] = False
                prev = now
            # Draw distinct positions after the assignments: same first
            # drop for B=1 and B=2. A uniform physical draw stays uniform
            # under the current bijection between positions and tickets.
            first = rng.integers(total, size=batch)
            second = rng.integers(total-1, size=batch)
            second += second >= first
            use = first < 4*d
            active[:, trials[use], first[use]] = True
            use = second < 4*d
            active[1, trials[use], second[use]] = True

        for i, n in enumerate((1, 2)):
            q = 0.25
            bounds = [p.drops(n, rounds=a) for a in range(1, 51)]
            a = int(np.argmin([z[1] for z in bounds]))
            low, high, limit = bounds[a]
            z = (1-q)*(1-n/total)**d
            measured = (4+active[i].sum(axis=1))/total
            expected = low+((1+d)/p.size-low)*z**rounds
            yield dict(d=d, b=p.b, total=total, gifts=n, years=t, runs=batch,
                       mean=measured.mean(), se=measured.std(ddof=1)/sqrt(batch),
                       finite_policy=expected, low=low, high=high, a=a+1, limit=limit)


def wind():
    # Verify the actual dispatch of individual pupils. Two extra pairs
    # supply the final forecast. Every nine-letter period is considered.
    for d in (5, 8, 14):
        p = Port(d)
        late = early = total = 0
        for repeat in product((1, 2), repeat=9):
            word = repeat*5
            blind = list(p.guide(word, early=False))
            signal = list(p.guide(word))
            for t, (x, y) in enumerate(zip(blind, signal, strict=True)):
                base = 4*p.size-2*min(p.b, t)
                missed = sum(p.failure(word, s)
                             for s in range(max(0, t-p.b-d), t-p.b))
                if x != base-2*missed or y != p.aid(word[:t], [2]*t):
                    raise AssertionError((d, repeat, t))
                total += 1
                late += x
                early += y
        yield dict(d=d, histories=512, observations=total, total_current=late,
                   total_forecast=early, different=0)


def one_miss():
    p = Port(995)
    word = (1, 2)+(1,)*(p.size+4)
    current = list(p.guide(word, early=False))
    forecast = list(p.guide(word))
    for t, (x, y) in enumerate(zip(current, forecast, strict=True)):
        yield dict(year=t, current=x, forecast=y, full=4*p.size)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    out = parser.parse_args().out
    out.mkdir(exist_ok=True, parents=True)
    for task in (audit, histories, rain, wind, one_miss):
        dump(out, task.__name__, list(task()))
