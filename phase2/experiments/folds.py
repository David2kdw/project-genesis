"""Learning the membrane orientation from past mornings, finite search.

One reader is a resettable deterministic transducer, trained only on
triangles. No clock, no separate readout depending on sequence length.
The enumeration includes unreachable states and permuted state labels.
"""
from __future__ import annotations

import argparse
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path

from .tables import dump

OUT = Path(__file__).resolve().parents[1] / "results" / "folds"
OLD = tuple(product((0, 1), repeat=3))
NEW = tuple(product((0, 1), repeat=5))


def last(state_map, word):
    s = 0
    for x in word:
        s = state_map[2*s+x]
    return s


@lru_cache(maxsize=4)
def counts(n):
    """old code (1 per error) -> histogram of number wrong relative to H.

    Only old-perfect rules are tried on the new task. Count labelled
    devices, not distinct functions. No sampling law for physical learners.
    """
    if n not in range(1, 5):
        raise ValueError("enumeration intended only for n=1..4")
    old, new = Counter(), Counter()
    for state_map in product(range(n), repeat=2*n):
        end = [last(state_map, w) for w in OLD]
        # Build a mask of rows ending at each state. A zero prediction
        # errs when the input has odd parity. Toggle masks for one outputs.
        mask = [0]*n
        for i, q in enumerate(end):
            mask[q] |= 1 << i
        codes = [sum((sum(w) % 2) << i for i, w in enumerate(OLD))]
        for toggle in mask:
            codes += [c ^ toggle for c in codes]
        old.update(codes)
        if 0 in codes:
            ends = [last(state_map, w) for w in NEW]
            for readout, code in enumerate(codes):
                if code == 0:
                    wrong = sum(((readout >> q) ^ sum(w)) & 1
                                for q, w in zip(ends, NEW))
                    new[wrong] += 1
    assert old[0] == new.total()
    assert old.total() == n**(2*n)*2**n
    return old, new


def teaching(n):
    """Number of sets which eliminate every error on triangles or pentagons.

    The labels are correct, all designs initially present, no replacement
    of any design that made a mistake. Require at least one old-perfect
    design and every survivor accurate on both tasks.
    """
    old, new = counts(n)
    if not old[0] or new[0] != old[0]:
        return Counter()
    winners = [s for s in range(256) if all(e == 0 or e & s for e in old)]
    return Counter(s.bit_count() for s in winners)


def exposure(sizes, limit=64):
    """Exact counts of independent series of equally likely old triples."""
    # Each k-subset receives this many histories, conditional on no other
    # words having been seen (onto maps into a *specified* set).
    ways = [1]+[0]*8
    for t in range(limit+1):
        win = sum(w*ways[k] for k, w in sizes.items())
        yield dict(days=t, histories=8**t, forcing=win, chance=win/8**t)
        ways = [0] + [k*(ways[k-1]+ways[k]) for k in range(1, 9)]


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    task, sets, trial = [], [], []
    for n in range(1, 5):
        old, new = counts(n)
        task.append(dict(states=n, distinct_old_behaviors=len(old),
                         labelled_devices=old.total(), perfect_on_3=old[0],
                         perfect_on_both=new[0], opposite_on_5=new[32]))
        sizes = teaching(n)
        for k in range(9):
            sets.append(dict(states=n, distinct_old_examples=k,
                             force_perfect_on_both=sizes[k]))
        for row in exposure(sizes):
            trial.append(dict(states=n, **row))
    dump(out, "rules", task)
    dump(out, "subsets", sets)
    dump(out, "days", trial)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUT)
    run(p.parse_args().out)
