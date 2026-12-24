"""Two overlapping seasons on a square with open boundaries (notes 9 and 10).

Evolve the available extra time x, not a preassigned infection bit.  No
weather-independent conclusions at unstable equality points from floats.
"""
from __future__ import annotations

import numpy as np

C = 10.
GAIN = 1.35
D = 6.
R0 = .6
R1 = 712 / 345


def advance(x: np.ndarray, d: float | np.ndarray, remnant: float) -> np.ndarray:
    """Advance one season without injections. All entries of d are in [5.8, 6.2]."""
    work = np.maximum(x - d, 0.)
    adjacent = np.zeros_like(work)
    adjacent[1:] += work[:-1]
    adjacent[:-1] += work[1:]
    adjacent[:, 1:] += work[:, :-1]
    adjacent[:, :-1] += work[:, 1:]
    influence = GAIN * adjacent + remnant * (work / (C - d))
    return np.minimum(influence, C)


def odd(n: int) -> np.ndarray:
    i, j = np.ogrid[:n, :n]
    return (i+j) % 2 == 1


def start(n: int, remnant: float, background: bool = False) -> np.ndarray:
    """Time 0 before injection. Background A was full at even positions at -1."""
    if n < 2 or not 0 <= remnant <= C:
        raise ValueError("Require n >= 2 and 0 <= remnant <= 10")
    if background:
        return np.where(odd(n), C, remnant)
    return np.zeros((n, n))


def masks(n: int, schedule: str) -> tuple[np.ndarray, ...]:
    """Masks for external injections, starting at t=0, in chronological order."""
    i, j = np.ogrid[:n, :n]
    a = np.zeros((n, n), dtype=bool)
    if schedule == "none":
        return (a,)
    if schedule in ("one", "pair"):
        k = (n - 1) // 2
        a[k, k] = True
        if schedule == "pair":
            a[k+1, k+1] = True
        return (a,)
    if schedule == "diagonal":
        return (i == j,)
    if schedule == "double":
        return i == j, i == j
    if schedule == "joint" and n >= 7:
        # K0 = n+1 construction. A and B alternate on the same 2 by 4 rectangle.
        for u, v in ((0, 0), (1, 1), (0, 3), (1, 2),
                     (2, 4), (3, 5), (5, 5), (6, 6)):
            a[u, v] = True
        np.fill_diagonal(a[7:, 7:], True)
        return (a,)
    if schedule in ("same", "both") and n % 8 == 4 and n >= 12:
        m = n // 4
        # Swap each adjacent pair of m-wide blocks of columns, no wrap-around edges.
        e = i == j
        o = ((i//m ^ 1)*m + i % m) == j
        if schedule == "same":
            return e, o
        return (e | o) & (i < n//2), (e | o) & (i >= n//2)
    raise ValueError(f"Invalid schedule {schedule!r} or incompatible side {n}")


def evolution(n: int, schedule: str, remnant: float, *, background: bool = False,
              seed: int | None = None, fixed: float = D, cut: int | None = None):
    """Yield (x,d) starting at t=0. Optional cut removes residue reaching t >= cut.

    Seed None gives homogeneous fixed d. Otherwise draw iid d on [5.8, 6.2).
    """
    if cut is not None and cut < 0:
        raise ValueError("Cut is a date >= 0")
    if not 5.8 <= fixed <= 6.2:
        raise ValueError("Duration outside the model")
    x = start(n, 0. if cut == 0 else remnant, background)
    drops = masks(n, schedule)
    rng = None if seed is None else np.random.Generator(np.random.PCG64(seed))
    t = 0
    while True:
        if t < len(drops):
            x[drops[t]] = C
        d = fixed if rng is None else rng.uniform(5.8, 6.2, x.shape)
        yield x, d
        t += 1
        x = advance(x, d, remnant if cut is None or t < cut else 0.)


def first_full(n: int, schedule: str, remnant: float, limit: int, **kwargs) -> int | None:
    """First t with all x=C, or None if not observed through 'limit' inclusive."""
    for t, (x, _) in enumerate(evolution(n, schedule, remnant, **kwargs)):
        if np.min(x) == C:
            return t
        if t >= limit:
            return None
