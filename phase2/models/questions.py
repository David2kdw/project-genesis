"""What is gained by changing the next probe? Hard budgets, fresh targets."""
from __future__ import annotations

from functools import cache
from itertools import combinations
from math import exp, log, log1p


def capacity(m: int, w: int, rounds: int, flip: bool = True) -> int:
    """Optimal success probability times m (eqs. 47-48)."""
    if m < 2 or w < 1 or rounds < 1:
        raise ValueError("Need m >= 2, w >= 1, rounds >= 1")
    a, b = divmod(max(0, w - 1 - int(flip)), rounds)
    return min(m, (1+a)**(rounds-b) * (2+a)**b)


def brute(m: int, w: int, rounds: int, flip: bool = True) -> int:
    """Solve the small cases directly on sets of possible (position, polarity).

    Score = #pairs with correct terminal choice. No interval/product formula.
    At any node each cut can be used at most once per batch without loss.
    For positive polarity states are bits 0,...,m-1 and in reversed polarity
    states are bits m,...,2m-1. A cut splits a set using its answer mask.
    """
    if m < 2 or w < 1 or rounds < 1:
        raise ValueError("Need m >= 2, w >= 1, rounds >= 1")
    block = (1 << m) - 1
    total = block + ((block << m) if flip else 0)
    cuts = [(1 << k)-1 for k in range(m+1)]
    if flip:
        cuts = [c | ((block ^ c) << m) for c in cuts]

    @cache
    def solve(states, probes, stages):
        # A final action guesses one position, either calibration.
        best = 1 + int(bool(states & (states >> m)))
        if not probes or not stages or best == states.bit_count():
            return best
        useful = [c for c in cuts if states & c and states & ~c]
        for length in range(1, min(len(useful), probes) + 1):
            for query in combinations(useful, length):
                family = [states]
                for c in query:
                    family = [v for s in family for v in (s & c, s & ~c) if v]
                best = max(best, sum(solve(s, probes-length, stages-1)
                                     for s in family))
                if best == states.bit_count():
                    return best
        return best

    score = solve(total, w-1, rounds)
    if flip:
        if score % 2:
            raise ArithmeticError("Unpaired score")
        score //= 2
    return score


def error_rate(p, f):
    """Rate function at a fraction f of score-one edges. p = Pr(score zero)."""
    if not 0 < p < 1 or not 0 <= f <= 1:
        raise ValueError("Invalid probability")
    if not f:
        return -log(p)
    if f == 1:
        return -log1p(-p)
    return f * log(f/(1.-p)) + (1.-f) * log((1.-f)/p)


def floor_score(p=11/1024, children=2):
    if not 0. < p < 1 or children < 2:
        raise ValueError("Need 0 < p < 1 and at least two children")
    if p * children >= 1.:
        return 0.
    lo, hi = 0., 1.-p
    for _ in range(65):
        mid = .5*(lo+hi)
        if error_rate(p, mid) > log(children):
            lo = mid
        else:
            hi = mid
    return .5*(lo + hi)


def bound(n: int, k: int) -> float:
    """Upper bound in (51) for one initial source, arbitrary permitted policies."""
    if n < 1:
        raise ValueError("Nonpositive depth")
    if k < 0:
        return 0.
    if k >= n:
        return 1.
    p, f = 11/1024, k/n
    z = min(1., max(1./1013, f*p/((1.-f)*(1.-p))))
    return exp(min(0., n*log(2.*(p+(1.-p)*z))-k*log(z)))


def tune(theta: int, polarity: int):
    """Compare a balanced tree with a calibrated single simultaneous batch.

    In the adaptive procedure, calibration can run beside the midpoint query.
    Both strategies spend 11 binary probes and one terminal action.
    """
    if not 1 <= theta <= 1024 or polarity not in (0, 1):
        raise ValueError("Invalid local state")

    def read(k):
        return int(theta <= k) ^ polarity

    # A fixed, nearly equally spaced list. At each leaf guess its lowest point.
    tests = [0] + [i*1024//11 for i in range(1, 11)]
    values = [read(k) for k in tests]
    lows = [k for k, y in zip(tests, values) if y == values[0]]
    flat_answer = max(lows) + 1

    # A fresh start on the same hidden world.
    zero, mid = read(0), read(512)
    lo, hi = (1, 512) if mid != zero else (513, 1024)
    while lo < hi:
        k = (lo + hi)//2
        if read(k) != zero:
            hi = k
        else:
            lo = k+1
    return lo, flat_answer
