"""Exact small challenge distributions. Tie averages use note 22, eq. 109.

These scoring functions are never used to select or edit controllers.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from itertools import product

import numpy as np

from .seams import Boards, ECHO, NO, YES, score_tables


@dataclass(frozen=True)
class Scene:
    exam: str
    first: int
    sign: int
    light: tuple[int, ...]
    possible: tuple[int, ...]

    def as_board(self, order):
        order = np.asarray(order)
        n = len(self.light) - 1
        rows = len(order)
        return Boards(np.tile(self.light, (rows, 1)),
                      np.full(rows, self.possible[0]),
                      order.reshape(rows, n), "blur" if self.exam == "blur" else "two",
                      np.tile(self.possible, (rows, 1)))


@lru_cache(maxsize=8)
def scenes(n):
    if n < 6 or n % 2:
        raise ValueError("use even n >= 6")
    suite = []
    for j, sign in product(range(n), (-1, 1)):
        single = tuple(sign if i <= j else -sign for i in range(n+1))
        suite.append(Scene("clear", j, sign, single, (j,)))
        if j < n - 1:
            masked = single[:j+1] + (0,) + single[j+2:]
            suite.append(Scene("blur", j, sign, masked, (j, j+1)))
        if j < n//2:
            second = j + n//2
            twin = single[:second+1] + (sign,) * (n-second)
            suite.append(Scene("two", j, sign, twin, (j, second)))
    return tuple(suite)


def answer_rates(a, b, u, v, echo, possible, allow=True):
    """Return P(success), P(ask) and P(success if direct), averaging ties.

    All positions in possible are equiprobable. Scores are integer vectors.
    """
    high = max(a)
    candidates = [i for i, val in enumerate(a) if val == high]
    m = len(possible)
    passive = sum(i in possible for i in candidates) / (len(candidates)*m)
    peak = max(b)
    if not allow or peak + echo*(len(candidates) > 1) <= high:
        return passive, 0, passive
    test = {i for i, val in enumerate(b) if val == peak}
    t = len(test)
    success = 0.0
    for j in test:
        maximum = high if len(candidates) > 1 or j != candidates[0] else max(
            val for i, val in enumerate(a) if i != j)
        others = {i for i, val in enumerate(a) if i != j and val == maximum}
        outside = others - test
        denom = t + len(outside)
        if j in possible:
            if a[j] + u > maximum:
                success += 1
            elif a[j] + u == maximum:
                success += t / denom
        if a[j] + v <= maximum:
            success += len(outside.intersection(possible)) / denom
            if a[j] + v < maximum:
                success += (t / denom) * len(others.intersection(possible)) / len(others)
    return success / (m*t), 1, passive


@lru_cache(maxsize=8)
def _codes(n):
    light = np.array([s.light for s in scenes(n)], dtype=np.int16)
    order = np.tile(np.arange(n), (len(light), 1))
    return Boards(light, np.zeros(len(light), int), order).codes()


def exam(w, n, echo, allow=True, fee=3):
    """One controller. Exhaust over all masked and paired locations and phases."""
    at, bt = score_tables(w[None, :])
    a = at[0, _codes(n)].tolist()
    b = bt[0, _codes(n)].tolist()
    weight = int(w[ECHO]) if echo else 0
    u, v = int(w[YES]), int(w[NO])
    rows = {key: [] for key in ("clear", "blur", "two", "interior", "edge")}
    for board, direct, probe in zip(scenes(n), a, b, strict=True):
        row = answer_rates(direct, probe, u, v, weight, board.possible, allow)
        rows[board.exam].append(row)
        if board.exam == "two":
            edge = 0 in board.possible or n-1 in board.possible
            rows["edge" if edge else "interior"].append(row)
    out = {}
    for key, group in rows.items():
        mean, ask, untested = np.mean(group, axis=0)
        out[key+"_ask"] = ask
        out[key+"_net"] = mean - ask*fee/16
        out[key+"_gain"] = mean - ask*fee/16 - untested
        if key == "clear":
            # e is the old-problem failure to get a correct answer directly.
            out["clear_e"] = np.mean([1 if r[1] else 1-r[0] for r in group])
    return out
