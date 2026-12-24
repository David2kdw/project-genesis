"""An unknown orientation, valuable observations, and closed paths.

Exact rational comparisons for notes 23 and 24. The floating CDF is only
a way to locate candidate integers. Integer arithmetic verifies both sides.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import comb
from pathlib import Path

from scipy.special import bdtr

from .tables import dump

OUT = Path(__file__).resolve().parents[1] / "results" / "membrane"
HALF = Q(1, 2)
STANDARD = Q(3, 16)


def two_sides(count, correct, cost):
    """One of two equally likely orientations, count conditionally iid signs.

    E[max(0, P(correct | signs) - 1/2 - cost)] takes the positive part
    *before* averaging. Here p is the probability of an informative sign
    in the correct direction. Output measured before any actual trial.
    """
    if count < 0 or not HALF <= correct <= 1 or not 0 < cost < HALF:
        raise ValueError
    correct = Q(correct)
    accuracy = rare = flexible = Q(0)
    for i in range(count+1):
        d = comb(count, i)
        pos = d*correct**i * (1-correct)**(count-i)
        neg = d*correct**(count-i) * (1-correct)**i
        likely = max(pos, neg)/2
        mass = (pos+neg)/2
        accuracy += likely
        surplus = likely - mass*(HALF+cost)
        if surplus > 0:
            rare += mass
            flexible += surplus
    return dict(accuracy=accuracy, committed=max(Q(0), accuracy-HALF-cost),
                flexible=flexible, use_if_flexible=rare)


def first_flexible(cost):
    if not 0 < cost < HALF:
        raise ValueError
    ratio = (1-cost)/cost
    required = (HALF+cost)/(HALF-cost)
    factor, n = Q(1), 0
    while factor <= required:
        factor *= ratio
        n += 1
    return n


@lru_cache(maxsize=64)
def error(n, cost):
    """Exact P(majority wrong) in n votes. A tie is broken fairly.

    A random deletion at even n gives the same probabilities of either
    majority decision, so only the odd sizes need to be computed.
    """
    if n < 0 or not 0 < cost < HALF:
        raise ValueError
    if n == 0:
        return HALF
    if n % 2 == 0:
        n -= 1
    a = cost.numerator
    b = cost.denominator - a
    k = n//2
    term = comb(n, k)*b**k * a**(n-k)
    total = term
    for i in range(k, 0, -1):
        term, rem = divmod(term*i*a, (n-i+1)*b)
        if rem:
            raise ArithmeticError("binomial recurrence")
        total += term
    return Q(total, (a+b)**n)


def first_committed(cost):
    if not 0 < cost < HALF:
        raise ValueError
    target = HALF-cost

    def enough(k):
        return bdtr(k, 2*k+1, float(1-cost)) < float(target)

    lo, hi = -1, 1
    while not enough(hi):
        hi *= 2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if enough(mid):
            hi = mid
        else:
            lo = mid
    n = 2*hi+1
    while error(n, cost) >= target:
        n += 2
    while n > 1 and error(n-2, cost) < target:
        n -= 2
    if not error(n, cost) < target <= error(n-1, cost):
        raise ArithmeticError("crossing")
    return n


def frontier(cost):
    f = first_flexible(cost)
    c = first_committed(cost)
    row = two_sides(f, 1-cost, cost)
    return dict(cost=str(cost), flexible_first=f,
                flexible_chance=float(row["use_if_flexible"]),
                flexible_gain=float(row["flexible"]),
                committed_first=c, before_error=float(error(c-1, cost)),
                at_error=float(error(c, cost)), committed_gain=float(HALF-cost-error(c, cost)))


def opening(k, cost=STANDARD):
    """A practiced neighbour who maximizes private returns, skips on equality."""
    if k < 1:
        raise ValueError
    value = Q(1, k) if k > 1 else Q(0)
    asks = value > cost
    row = two_sides(int(asks), 1-value, cost)
    return dict(k=k, old_ask=int(asks), old_gain=float(max(0, value-cost)),
                old_return=float(Q(1, k)+max(0, value-cost)),
                outsider_accuracy=float(row["accuracy"]),
                outsider_gain=float(row["flexible"]))


def signs(n, edges):
    """Plausible observations, counted independently under both orientations."""
    plus = Counter(tuple(s[a]*s[b] for a, b in edges)
                   for s in product((-1, 1), repeat=n))
    minus = Counter({tuple(-v for v in row): k for row, k in plus.items()})
    match = sum(max(plus[w], minus[w]) for w in plus.keys() | minus.keys())
    return Q(match, 2**(n+1))


def two_colours(n, edges):
    adjacent = [[] for _ in range(n)]
    for i, j in edges:
        adjacent[i].append(j)
        adjacent[j].append(i)
    colour = [None]*n
    for i in range(n):
        if colour[i] is not None:
            continue
        stack = [i]
        colour[i] = 0
        while stack:
            j = stack.pop()
            for k in adjacent[j]:
                if colour[k] is None:
                    colour[k] = 1-colour[j]
                    stack.append(k)
                if colour[k] == colour[j]:
                    return False
    return True


def graphs(n):
    """All labelled simple graphs, including disconnected ones."""
    pairs = list(combinations(range(n), 2))
    for m in range(len(pairs)+1):
        count = Counter()
        for edges in combinations(pairs, m):
            accuracy = signs(n, edges)
            if accuracy != (HALF if two_colours(n, edges) else 1):
                raise ArithmeticError("odd cycle")
            count[accuracy] += 1
        yield dict(n=n, edges=m, half=count[HALF], certain=count[1])


def generate(out):
    out.mkdir(parents=True, exist_ok=True)
    prices = (STANDARD, Q(1, 4), Q(1, 3), Q(3, 8), Q(2, 5),
              Q(9, 20), Q(19, 40), Q(49, 100))
    dump(out, "thresholds", [frontier(c) for c in prices])
    dump(out, "single", [opening(k) for k in range(1, 10)])
    dump(out, "when", [dict(k=k, n=n, **{key: float(v) for key, v in
                         two_sides(n, 1-Q(1, k), STANDARD).items()})
                       for k in range(2, 6) for n in range(9)])
    dump(out, "graphs", [row for n in range(1, 7) for row in graphs(n)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    generate(parser.parse_args().out)
