"""Small rational enclosures for the arguments in notes 18 and 19.

Only the proposals use floating point. Verification uses rational arithmetic
and Taylor brackets for exp(-t), t >= 0. No simulation data are used.
"""
from __future__ import annotations

import argparse
import math
from fractions import Fraction as Q
from pathlib import Path

from phase2.experiments.tables import dump

ZERO, ONE, HALF = Q(0), Q(1), Q(1, 2)
# States combine symmetric types only. Matrix entries multiply the
# unknown fraction of the entire population in each class of the giant.
COMMON = ((4,),)
LOCAL = ((4, HALF), (HALF, HALF))
TWO = ((Q(9, 4), HALF), (HALF, HALF))
RIM = ((4, 0, HALF), (0, Q(4, 7), HALF), (HALF, HALF, HALF))
MISS = ((2, 0, HALF), (0, Q(4, 6), HALF), (HALF, HALF, HALF))
OUT = Path(__file__).resolve().parents[1]/"results"/"islands"


def exp_neg(t, upper):
    if t < 0:
        raise ValueError(t)
    # Taylor remainder has the sign of the first omitted term.
    p = ONE
    for k in range(40 if upper else 41, 0, -1):
        p = 1-p*t/k
    return p


def field(row, v):
    return sum(c*a for c, a in zip(row, v, strict=True))


def proposed_bound(matrix, mass, upper):
    # Work from a float trial vector, rounded to a multiple of 10^-18.
    vals = list(map(float, mass))
    mask = [[float(c) for c in row] for row in matrix]
    for _ in range(10000):
        p = [-float(w)*math.expm1(-field(row, vals))
             for row, w in zip(mask, mass)]
        if max(abs(a-b) for a, b in zip(p, vals)) < 1e-16:
            break
        vals = p
    for prop in (1e-13, 1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, .00001):
        scale = 1+prop if upper else 1-prop
        v = [Q(round(a*10**18*scale), 10**18) if w > 0 else ZERO
             for a, w in zip(p, mass)]
        if any(a <= 0 and w > 0 for a, w in zip(v, mass)):
            continue
        # A lower bound needs Phi(v) >= v. An upper bound needs a
        # strictly positive supersolution on all types with mass.
        image = [w*(1-exp_neg(field(row, v), not upper))
                 for row, w in zip(matrix, mass)]
        if all(a >= b if upper else a <= b for a, b in zip(v, image)):
            return sum(v)
    raise ArithmeticError(f"uncertified {mass}, {upper}, {p}")


def giant(matrix, low, high):
    if not all(0 <= a <= b for a, b in zip(low, high, strict=True)):
        raise ArithmeticError((low, high))
    return (proposed_bound(matrix, low, False),
            proposed_bound(matrix, high, True))


def single(x, unified):
    lo, hi = x
    if unified:
        return giant(COMMON, [(1+7*lo)/8], [(1+7*hi)/8])
    return giant(LOCAL, [lo, 1-hi], [hi, 1-lo])


def rim(x, z, split=False):
    # z counts isolates. Macro mass x occupies one or two colors.
    lo, hi = x
    s, t = z
    a, b = max(ZERO, (1-hi-t)/8), (1-lo-s)/8
    k = 2 if split else 1
    matrix = MISS if split else RIM
    low = [lo+k*a, (8-k)*a, s]
    high = [hi+k*b, (8-k)*b, t]
    size = giant(matrix, low, high)
    # P(isolated) = sum_i p_i exp(-sum_j K_ij p_j).
    def isolates(masses, exposure, up):
        val = sum(w*exp_neg(field(row, exposure), up)
                  for row, w in zip(matrix, masses))
        scaled = val*10**16
        return Q(math.ceil(scaled) if up else math.floor(scaled), 10**16)
    return size, (isolates(low, high, False), isolates(high, low, True))


def point(x):
    return (x, x)


def check(ok):
    if not ok:
        raise ArithmeticError("failed to certify the claimed bound")


def rows():
    out = []

    def keep(branch, day, x, z=None):
        def show(v, up=False):
            num = (math.ceil if up else math.floor)(v*10**12)
            return f"{num//10**12}.{num%10**12:012d}"
        out.append(dict(route=branch, t=day, giant_low=show(x[0]),
                        giant_high=show(x[1], True),
                        isolated_low=show(z[0]) if z else "",
                        isolated_high=show(z[1], True) if z else ""))

    x = point(ONE)
    for t in range(1, 52):
        check(x[0] > Q(1, 7))
        x = single(x, True)
        keep("common-from-full", t, x)
    check(0 < x[0] <= x[1] < Q(1, 7))
    for switch, last in [(1, 15), (2, 19), (3, 10)]:
        x = point(HALF)
        for t in range(1, last+1):
            x = single(x, t <= switch)
            keep(f"aligned-switch-{switch}", t, x)
        check(x[0] > Q(".9") if switch < 3 else x[1] < Q(".22"))
    x = giant(TWO, [HALF, HALF], [HALF, HALF])
    keep("always-local", 1, x)
    check(x[1] < Q(".22"))
    y = giant(COMMON, [Q(5, 16)], [Q(5, 16)])
    keep("miss-common-one-color", 1, y)
    check(y[1] < Q(".11606"))
    x = single((2*y[0], 2*y[1]), True)
    keep("miss-common-rejoin", 2, x)
    check(x[1] < Q(1, 7))
    x, z = rim(point(HALF), point(HALF), split=True)
    keep("islands-apart", 1, x, z)
    check(x[1] < Q(".12"))
    x, z = point(HALF), point(HALF)
    for t in range(1, 17):
        x, z = rim(x, z)
        keep("islands-together", t, x, z)
    check(x[0] > Q(".9") and x[0]+z[0] > Q(".98"))
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    path = parser.parse_args().out
    path.mkdir(parents=True, exist_ok=True)
    dump(path, "bounds", rows())
