"""T89. Learning from complete local records rather than observing payoffs.

One column describes rules used throughout an independent batch. Columns
represent independent repetitions. All changes take effect in the NEXT
batch. Counts are sufficient because assignments across cases are iid.
"""
import numpy as np
from scipy.stats import binom

from .beacons import OPEN


def decide(successes, records, old):
    """Strictly prefer opening. In an unobserved cell keep the old decision."""
    return np.where(records > 0, 7*successes > 3*records, old)


def empirical(coast, previous, size, rng):
    """Generate a batch and revise all the rules simultaneously.

    We need two totals at the first bay, and a 2x2 table at each successor.
    Split histories by the first action, then by the most recent action.
    Their full strings are irrelevant for the revision. Do not draw
    independently for different sites' tables: they share the same cases.
    """
    if (size < 1 or previous.ndim != 2 or previous.shape[0] != coast.n
            or not np.isin(previous[0], (0, OPEN)).all()
            or not np.isin(previous, (0, 1, 2, 3)).all()):
        raise ValueError("need positive size and one valid profile per column")
    s, avail = float(coast.short), float(1-coast.absent)
    hit, false = float(coast.hit), float(coast.false)
    following = np.empty_like(previous)
    first = rng.binomial(size, np.where(previous[0] == OPEN, avail, s))
    total = np.stack([size-first, first])
    active = np.stack([np.zeros_like(first), first])
    for j in range(1, coast.n):
        true_light = rng.binomial(active, hit)
        light = true_light+rng.binomial(total-active, false)
        yes, bright = true_light.sum(axis=0), light.sum(axis=0)
        old_dark = (previous[j] & 1) != 0
        old_bright = (previous[j] & 2) != 0
        following[j] = (2*decide(yes, bright, old_bright)
                        + decide(active.sum(axis=0)-yes, size-bright, old_dark))
        willing = light*old_bright+(total-light)*old_dark
        active = (rng.binomial(willing, avail)
                  + rng.binomial(total-willing, s))
    following[0] = OPEN*decide(active[1], first, previous[0] == OPEN)
    return following


def crossing(size, open_first, last_if_first):
    """Probability that a waiting first site switches in a single batch.

    open_first: rate of first opening under the *old* rules.
    last_if_first: end-site opening rate conditional on first opening.
    Evaluate the exact binomial mixture in floating point.
    """
    k = np.arange(1, size+1)
    return float(np.dot(binom.pmf(k, size, float(open_first)),
                        binom.sf(3*k//7, k, float(last_if_first))))


def actual_rates(coast, rules):
    """Conditional on a matrix of rules, integrate out the next batch."""
    s, g = float(coast.short), float(coast.cautious)
    out = np.empty_like(rules, dtype=np.float64)
    out[0] = s+g*(rules[0] == OPEN)
    for i in range(1, coast.n):
        lit = out[i-1]*float(coast.hit)+(1-out[i-1])*float(coast.false)
        yes = lit*(rules[i] >> 1)+(1-lit)*(rules[i] & 1)
        out[i] = s+g*yes
    return out


def counted_crossing(size, chance, success):
    """Integer audit of crossing(), returning numerator and denominator.

    A case is relevant with probability a/b. Conditional on relevance
    it succeeds with probability e/d. At k relevant cases, keep d**k
    times both the tail above floor(3k/7) and the mass at that boundary.
    """
    if size < 0 or not 0 < chance < 1 or not 0 < success < 1:
        raise ValueError("interior probabilities and nonnegative size required")
    a, b = chance.numerator, chance.denominator
    e, d = success.numerator, success.denominator
    weight = (b-a)**size
    on, tail, total = 1, 0, 0
    old_j = 0
    for k in range(1, size+1):
        weight = (weight*(size-k+1)*a)//(k*(b-a))
        j = 3*k//7
        tail = d*tail+e*on
        if j == old_j:
            on = (on*k*(d-e))//(k-j)
        else:
            on = (on*k*e)//j
            tail -= on
        total = d*total+weight*tail
        old_j = j
    return total, (b*d)**size
