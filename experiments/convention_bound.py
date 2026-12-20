"""F2. Integer enclosure for a biased trajectory and rational invariant region.

Independent of the signed moments and the stochastic simulator. Offsets 0 and 1
mean the two signs. A mark 2 stands for an independent uniform symbol.
"""
from __future__ import annotations

from fractions import Fraction as Q
from itertools import product
from math import comb, lcm
from pathlib import Path

from .common import table

OUT = Path("results/conventions")
STATES = tuple(product(range(2), range(2), range(3)))
READERS = tuple(product(range(2), repeat=2))
FULL = tuple(i for i, s in enumerate(STATES) if s[2] < 2)
BIAS = Q(1, 10**6)
BOX = tuple(Q(y, 10000) for y in (292, 133, 23, 137, 144, 86, 111))
EPS = Q(3, 10000)


def probability(state):
    w, r, k = state
    return Q(1, 2) if k == 2 else Q(19 if k == r else 1, 20)


def tickets(state):
    """Enumerate finite successes first. No use of the reduced moment formulas."""
    m, setting, reset, keep, local = probability(state), Q(13, 20), Q(4, 5), Q(19, 20), Q(3, 5)
    lose = reset * (1-m) * setting
    win = reset * m * (1-setting)
    reserved, pooled = Q(0), Q(0)
    for n, chance in enumerate((lose, 1-lose-win, win)):
        for delivered in range(n+1):
            mass = chance * comb(n, delivered) * keep**delivered * (1-keep)**(n-delivered)
            h = local if delivered else Q(0)
            reserved += h * mass
            pooled += (delivered-h) * mass
    return reserved, pooled


def copy(source, target):
    return Q(997 if source == target else 3, 1000)


def weights():
    h, p = zip(*(tickets(s) for s in STATES))
    home, pool, places = {}, {}, {}
    for k in (0, 1):
        places[k] = tuple((1-x) * (w == k) for x, (w, r, _) in zip(h, STATES))
    for a, b in READERS:
        trans = tuple(copy(w, a)*copy(r, b) for w, r, _ in STATES)
        pool[a, b] = tuple(x*y for x, y in zip(p, trans))
        for k in range(3):
            home[a, b, k] = tuple(x*y*(k == w) for x, y, (w, r, _) in zip(h, trans, STATES))
    total = tuple(x+y for x, y in zip(h, p))
    return dict(h=h, p=p, total=total, **{str(k): v for k, v in places.items()}), home, pool


def ceiling(x, y):
    return -(-x//y)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def prove_path(digits=512, steps=600, bias=BIAS):
    """Enclose census fractions by scaled integers, rounding out after each step."""
    a, h, p = weights()
    unit = 10**digits
    den = lcm(*(x.denominator for matrix in (a, h, p)
                for row in matrix.values() for x in row))
    scale = den*unit
    def integers(matrix):
        return {key: tuple(int(den*y) for y in row) for key, row in matrix.items()}
    a, h, p = map(integers, (a, h, p))
    init = ((1+bias)/2, (1-bias)/2)
    raw = [unit*init[w]*init[r]*(k == 2) for w, r, k in STATES]
    if any(x.denominator != 1 for x in raw):
        raise ArithmeticError("founder frequencies need more digits")
    lo = hi = list(map(int, raw))
    full = True
    records = []
    for t in range(steps+1):
        if not all(0 <= x <= y <= unit for x, y in zip(lo, hi)):
            raise ArithmeticError(f"invalid interval at {t}")
        if full and not sum(lo) <= unit <= sum(hi):
            raise ArithmeticError(f"full mass lost at {t}")
        low_n, high_n = (unit, unit) if full else (sum(lo), min(sum(hi), unit))
        dl, du = dot(a["total"], lo), dot(a["total"], hi)
        if dl <= scale <= du:
            raise ArithmeticError(f"capacity branch undecided at {t}")
        cap = dl > scale
        width = max(y-x for x, y in zip(lo, hi))
        records.append(dict(t=t, full=int(full), next_full=int(cap),
                            low=low_n, high=high_n, width=width, lo=lo, hi=hi))
        if t == steps:
            break
        if cap:
            lower, upper = dot(a["p"], lo), dot(a["p"], hi)
        else:
            lower, upper = scale-dot(a["h"], hi), scale-dot(a["h"], lo)
        if not 0 < lower <= upper:
            raise ArithmeticError(f"pool denominator undecided at {t}")
        free = [(dot(a[str(k)], lo), dot(a[str(k)], hi)) for k in (0, 1)]
        free.append((den*(unit-high_n), den*(unit-low_n)))
        new_lo, new_hi = [], []
        for state in STATES:
            i, j, k = state
            v0, v1 = free[k]
            w = p[i, j]
            new_lo.append((dot(h[state], lo)*upper + dot(w, lo)*v0)//(den*upper))
            new_hi.append(ceiling(dot(h[state], hi)*lower + dot(w, hi)*v1, den*lower))
        lo, hi, full = new_lo, new_hi, cap
    return unit, records


def check_path():
    unit, rows = prove_path()
    last = rows[-1]
    if not last["full"] or any(last["hi"][i] for i, (_, _, k) in enumerate(STATES) if k == 2):
        raise ArithmeticError("missing occupancy or marks at the end")
    if not all(last["hi"][i] < b*unit for b, i in zip(BOX, FULL[1:])):
        raise ArithmeticError("last point not in open box")
    for row in rows:
        if row["t"] != 467 and row["low"] <= rows[467]["high"]:
            raise ArithmeticError("minimum time not separated")
    if not Q(183917, 10**6) < Q(rows[467]["low"], unit) <= Q(
            rows[467]["high"], unit) < Q(183918, 10**6):
        raise ArithmeticError("minimum location missed")
    if max(row["width"] for row in rows)*10**20 >= unit:
        raise ArithmeticError("large interval width")
    for row in rows:
        w = row["width"]
        # Output certified outward decimal bounds. Never use these strings in the proof.
        def dec(x, high=False):
            scaled = (ceiling if high else int.__floordiv__)(x*10**14, unit)
            return f"{scaled//10**14}.{scaled%10**14:014d}"
        yield dict(t=row["t"], full=row["full"], next_full=row["next_full"],
                   n_lower=dec(row["low"]), n_upper=dec(row["high"], True),
                   width_strictly_below_power10=len(str(w))-512 if w else "",
                   **{"upper_"+"".join(map(str, s)): dec(y, True)
                      for s, y in zip(STATES, row["hi"])})


def box_certificate():
    a, h, p = weights()
    def top(row):
        main = row[FULL[0]]
        return main+sum(max(Q(0), row[i]-main)*b for i, b in zip(FULL[1:], BOX))
    def bottom(row):
        return -top(tuple(-x for x in row))
    total = bottom(a["total"])
    size = bottom(a["p"])
    if not (total > Q(113, 100) and size > Q(58, 100) and sum(BOX) < Q(1, 10)):
        raise ArithmeticError("insufficient capacity or excess error")
    for i, b in zip(FULL[1:], BOX):
        w, r, k = STATES[i]
        bound = top(h[w, r, k]) + min(1, top(p[w, r])/size)*top(a[str(k)])
        slack = b-bound
        if not slack > Q(19, 10000) > 5*EPS:
            raise ArithmeticError("no stochastic margin")
        yield dict(state=f"{w}{r}{k}", max=str(b), upper=str(bound),
                   inward=str(slack), numeric=float(slack), needed=str(5*EPS),
                   min_tickets=str(total), min_spare=str(size))


if __name__ == "__main__":
    table(OUT/"inward.csv", box_certificate())
    table(OUT/"certificate.csv", check_path())
