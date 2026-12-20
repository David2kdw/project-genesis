"""Enumerate all assignments and changed signs for K<=3, independent of count code."""
from __future__ import annotations

from collections import defaultdict
from itertools import product, permutations
from math import comb, perm, prod

import numpy as np


def delivered(rule, r, k):
    """(reserved, spare, probability), integrating physical random variables."""
    total = defaultdict(float)
    for delta in range(2):
        for reset in (False, True):
            for mask in range(2) if k == 2 else [k]:
                for result in (0, 1):
                    old = (delta+r-mask) % 2
                    new = result if reset else old
                    attempts = 1+new-old
                    prob = (rule.same if delta == 0 else 1-rule.same)
                    prob *= rule.reset if reset else 1-rule.reset
                    prob *= rule.setting if result == 0 else 1-rule.setting
                    if k == 2:
                        prob *= .5
                    for n in range(attempts+1):
                        p = prob * comb(attempts, n)*rule.success**n*(1-rule.success)**(attempts-n)
                        for home in (0, 1) if n else (0,):
                            chance = (rule.local if home else 1-rule.local) if n else 1.
                            total[home, n-home] += p*chance
    return [(h, s, p) for (h, s), p in total.items() if p > 0]


def exact(rule, sites, shuffle=False, collision=False):
    """Key is sorted tuple of child (w,r,k) class indices, 0..11. Empty = ()."""
    K = len(sites)
    if rule.d != 2 or K > 3 or K == 0:
        raise ValueError("require one to three binary sites")
    marks = [s[0] if s else 2 for s in sites]
    pre = defaultdict(float)
    choices = [delivered(rule, r[1], r[2]) if r else [(0, 0, 1.)] for r in sites]
    for draw in product(*choices):
        prob = prod(a[2] for a in draw)
        pool = [i for i, a in enumerate(draw) for _ in range(a[1])]
        free = [i for i, a in enumerate(draw) if not a[0]]
        kept = [(i, i) for i, a in enumerate(draw) if a[0]]
        def pairings():
            s, f = len(pool), len(free)
            if collision and s and f:
                for dest in product(free, repeat=s):
                    groups = sorted(set(dest))
                    applicants = [[p for p, b in zip(pool, dest) if b == c] for c in groups]
                    den = f**s*prod(len(ids) for ids in applicants)
                    for winners in product(*applicants):
                        yield zip(winners, groups), den
            elif s >= f:
                for labels in permutations(pool, f):
                    yield zip(labels, free), perm(s, f)
            else:
                for destinations in permutations(free, s):
                    yield zip(pool, destinations), perm(f, s)
        for pairs, den in pairings():
            paired = kept+list(pairs)
            parents = [a for a, _ in paired]
            destinations = [b for _, b in paired]
            if shuffle:
                den *= perm(len(parents), len(parents))
            for order in permutations(parents) if shuffle else (parents,):
                types = tuple(sorted((sites[a][0], sites[a][1], marks[b])
                                     for a, b in zip(order, destinations)))
                pre[types] += prob/den
    answer = defaultdict(float)
    for types, prob in pre.items():
        for flips in product((0, 1), repeat=2*len(types)):
            z = sum(flips)
            chance = rule.change**z*(1-rule.change)**(len(flips)-z)
            if not chance:
                continue
            counts = tuple(sorted(6*(w ^ flips[2*i])+3*(r ^ flips[2*i+1])+k
                                  for i, (w, r, k) in enumerate(types)))
            answer[counts] += chance*prob
    return dict(answer)


def law(masses, cap):
    """Construct the finite transient matrix (census states are unlabeled)."""
    from itertools import combinations_with_replacement
    if cap < 1 or cap > 3:
        raise ValueError("need one to three sites")
    states = tuple(key for n in range(cap+1)
                   for key in combinations_with_replacement(range(12), n))
    idx = {key: i for i, key in enumerate(states)}
    mat = np.zeros((len(states), len(states)))
    for i, key in enumerate(states):
        sites = [tuple(map(int, np.unravel_index(a, (2, 2, 3)))) for a in key]
        for child, p in exact(masses, sites+[None]*(cap-len(key))).items():
            mat[i, idx[child]] = p
    return states, mat


def founder_law(states, cap):
    idx = {key: i for i, key in enumerate(states)}
    pi = np.zeros(len(states))
    for initial in product([2, 5, 8, 11], repeat=cap):
        pi[idx[tuple(sorted(initial))]] += 4.**(-cap)
    return pi
