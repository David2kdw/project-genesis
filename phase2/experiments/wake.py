"""T89. Exact responses, moving rules and repeated finite local surveys."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

import numpy as np

from ..models.beacons import Coast, OPEN, WAIT, BRIGHT
from ..models.wake import crossing, counted_crossing, empirical, actual_rates
from .beacons import code
from .tables import dump


OUT = Path(__file__).resolve().parents[1]/"results"/"wake"
SEED = 458355
RUNS = 512
SIZES = (1, 10, 100, 1000, 10000)
TAKE = (1, 2, 5, 12, 25, 34, 50, 75, 100)


def location(false, absent):
    return Coast(64, Q(9, 10), Q(false, 100), Q(1, 20), Q(absent, 100))


def waves():
    for false, initial in ((0, "low"), (0, "first"), (4, "low"), (8, "first")):
        c = location(false, 0)
        p = (WAIT,)*64 if initial == "low" else (OPEN,)+(WAIT if false else BRIGHT,)*63
        seen = set()
        for step in range(1000):
            yield dict(false=c.false, start=initial, step=step, profile=code(p),
                       open=p.count(OPEN), last=float(c.rates(p)[-1]),
                       if_first=float(c.rates(p, True)[-1]), repeated=int(p in seen))
            if p in seen:
                break
            seen.add(p)
            p = c.update(p)
        else:
            raise ArithmeticError("unexpectedly long orbit")


def wave_bits(x):
    """Rule o at a site is recorded by the corresponding set bit (T89)."""
    return ((x << 1 | x << 2) & ((1 << 64)-1)) | int(bool(x >> 50))


def reach():
    """Individual disturbances in an otherwise stationary bright-only chain."""
    c = location(0, 0)
    all_sites = (1 << 64)-1
    for i in range(64):
        state, step, first = 1 << i, 0, -1
        # Check one step against the unabridged update on each singleton.
        p = [WAIT]+[BRIGHT]*63
        p[i] = OPEN
        comparison = sum((r == OPEN) << j for j, r in enumerate(c.update(tuple(p))))
        if wave_bits(state) != comparison:
            raise ArithmeticError((i, comparison))
        while state != all_sites:
            if first < 0 and state & 1:
                first = step
            state = wave_bits(state)
            step += 1
            if step > 1000:
                raise ArithmeticError("did not reach everyone")
        yield dict(source=i+1, first=first, full=step)


def threshold_cases():
    for f, h in product((0, 4, 8), (0, 1)):
        c = location(f, h)
        for name, rules in (("stay", (WAIT,)*64), ("relay", (WAIT,)+(BRIGHT,)*63)):
            u = c.rates(rules, True)[-1]
            for m in SIZES:
                yield dict(false=c.false, absent=c.absent, prior=name, size=m,
                           conditional=float(u), switch=crossing(m, c.short, u))


def equal_cost():
    """Certify strict bounds using integer tails and rational arithmetic."""
    c = location(0, 0)
    if not Q(43, 125) < c.with_relay(Q(1)) < Q(69, 200):
        raise ArithmeticError("first-seat probabilities")
    checks = (
        (1000, Q(1, 20), Q(43, 125), Q(1, 10), "above"),
        (1000, Q(371, 2000), Q(181, 371), Q(9, 10), "above"),
        (10000, Q(1, 20), Q(69, 200), Q(56, 10**6), "below"),
    )
    for m, p, q, limit, test in checks:
        a, b = counted_crossing(m, p, q)
        if not (a > b*limit if test == "above" else a < b*limit):
            raise ArithmeticError((m, p, q, limit))
        yield dict(size=m, chance=p, success=q, value=a/b, test=test, limit=limit)
    small_error = (63*Q(191, 200)**1000+Q(9, 10)**399
                   + 64000*Q(19, 20)**1000+2**62*Q(11, 20)**200)
    large_upper = 100*(Q(56, 10**6)+63*Q(9, 10)**10000)
    if not (small_error < Q(1, 10**15) and large_upper < Q(6, 1000)):
        raise ArithmeticError("equal-cost comparison")


def sample(args):
    f, h, size = args
    c = location(f, h)
    rng = np.random.default_rng([SEED, f, h, size])
    rules = np.zeros((c.n, RUNS), dtype=np.int8)
    first = np.zeros(RUNS, dtype=int)
    full = np.zeros(RUNS, dtype=int)
    results = []
    key = dict(false=c.false, absent=c.absent, size=size)
    for t in range(1, TAKE[-1]+1):
        rules = empirical(c, rules, size, rng)
        first[(first == 0) & (rules[0] == OPEN)] = t
        everyone = (rules == OPEN).all(axis=0)
        full[(full == 0) & everyone] = t
        if t in TAKE:
            pred = actual_rates(c, rules)
            results.append(dict(**key, step=t, runs=RUNS,
                                first_ever=int((first > 0).sum()),
                                ever=int((full > 0).sum()),
                                now=int(everyone.sum()),
                                rules_open=(rules == OPEN).mean(),
                                rules_bright=(rules == BRIGHT).mean(),
                                first=pred[0].mean(), last=pred[-1].mean(),
                                coast=pred.mean()))
    records = [dict(**key, run=j, first=first[j], full=full[j],
                    n_open=int((rules[:, j] == OPEN).sum())) for j in range(RUNS)]
    return results, records


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--workers", type=int, default=1)
    a = parser.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    dump(a.out, "history", list(waves()))
    dump(a.out, "reach", list(reach()))
    dump(a.out, "threshold", list(threshold_cases()))
    dump(a.out, "bounds", list(equal_cost()))
    settings = list(product((0, 4, 8), (0, 1), SIZES))
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        summaries, observations = zip(*pool.map(sample, settings))
    dump(a.out, "batches", sum(summaries, []))
    dump(a.out, "times", sum(observations, []))
    print(len(settings)*RUNS, "histories of", TAKE[-1], "revisions")


if __name__ == "__main__":
    main()
