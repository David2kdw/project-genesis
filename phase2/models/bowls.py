"""Sustainable coalitions of calendar keepers, T76–79.

An array f[site, out] names the required input. One period (morning or
evening) per array. Slot labels are zero based. Nothing stochastic happens
when the calendar is played; all randomness is in creating the calendar.
"""
from itertools import product
from math import gcd, isqrt

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import maximum_flow


def days(n, m):
    """Nonnegative n-tuples summing to m, in lexicographic order."""
    if n < 1 or m < 0:
        raise ValueError("bad size")
    if n == 1:
        yield (m,)
        return
    for a in range(m+1):
        for rest in days(n-1, m-a):
            yield (a, *rest)


def harbor(n: int, m: int):
    if n < 3 or m < 1:
        raise ValueError("at least three sites and one token needed")
    num = {x: j for j, x in enumerate(days(n, m))}
    early = np.empty((n, len(num)), dtype=np.int64)
    late = np.empty_like(early)
    for x, k in num.items():
        for i in range(n):
            j = (i+1) % n
            for a, b, board in ((i, j, early), (j, i, late)):
                if x[a] == 0:
                    board[i, k] = k
                else:
                    y = list(x)
                    y[a] -= 1
                    y[b] += 1
                    board[i, k] = num[tuple(y)]
    return np.array(list(num)), early, late


def rows(f):
    return np.stack([np.bincount(r, minlength=len(r)) for r in f])


def relabel(f, perm):
    """Conjugate each map by its row's bijection."""
    if f.shape != perm.shape:
        raise ValueError("wrong dimensions")
    if not (np.sort(perm, axis=1) == np.arange(f.shape[1])).all():
        raise ValueError("need a permutation")
    changed = np.empty_like(f)
    np.put_along_axis(changed, perm, np.take_along_axis(perm, f, axis=1), axis=1)
    return changed


def shuffle(rng, x, groups, rate):
    """Family labels, -1 for no change. Independent of the other families."""
    if not 0 <= rate <= 1:
        raise ValueError("need a probability")
    good = np.flatnonzero(x.min(axis=1) > 0)
    perm = np.tile(np.arange(len(x)), (len(groups), 1))
    for family in sorted(set(groups)-{-1}):
        marked = good[rng.random(len(good)) < rate]
        new = rng.permutation(marked)
        for i, g in enumerate(groups):
            if g == family:
                perm[i, marked] = new
    return perm


def squares(x, m):
    """Deterministic T77 design. Distinct endpoints in the same row retain
    the order of the directed lines, including the incomplete lines.
    """
    n = x.shape[1]
    step = isqrt(m-1)+1
    while gcd(step, n-1) != 1:
        step += 1
    mark = np.flatnonzero((x.min(axis=1) > 0) & ((x @ np.arange(n)) % step == 0))
    k = 0
    while (k+2)**n <= len(mark):
        k += 2
    if k < 2:
        raise ValueError("not enough marks for one cube")
    grid = mark[:k**n].reshape((k,)*n)
    perm = np.tile(np.arange(len(x)), (n, 1))
    for i in range(n):
        # Fixed outside counts identify each original line. Positive f_i
        # reduces coordinate i, hence decreasing i order within the line.
        others = [j for j in range(n) if j not in (i, (i+1) % n)]
        keys = [-x[mark, i]]+[x[mark, j] for j in others]
        old = mark[np.lexsort(tuple(keys))]
        lines = np.moveaxis(grid, i, -1).reshape(-1, k).copy()
        odd = np.fromiter((sum(z) % 2 for z in product(range(k), repeat=n-1)), bool)
        lines[odd] = lines[odd, ::-1]
        perm[i, old] = np.r_[lines.ravel(), mark[k**n:]]
    return perm, step, k, mark

def balance(u, v, value, n, *, prices=False):
    """Max-weight balanced subset of unit arcs, certified by integer prices."""
    j = np.arange(len(u))
    mat = coo_matrix((np.r_[np.ones(len(j)), -np.ones(len(j))],
                      (np.r_[v, u], np.r_[j, j])), shape=(n, len(j))).tocsc()
    mat.eliminate_zeros()
    result = linprog(-value, A_eq=mat, b_eq=np.zeros(n), bounds=(0, 1),
                     method="highs-ds")
    if not result.success:
        raise ArithmeticError(result.message)
    keep = np.rint(result.x).astype(np.int64)
    price = np.rint(result.eqlin.marginals).astype(np.int64)
    primal = int(value @ keep)
    # Adding any potential gradient to all profits preserves the objective
    # on balanced solutions. Taking every positive adjusted profit is a bound.
    upper = int(np.maximum(0, value+price[v]-price[u]).sum())
    if (not np.isin(keep, [0, 1]).all()
            or not np.array_equal(np.bincount(v[keep == 1], minlength=n),
                                  np.bincount(u[keep == 1], minlength=n))
            or upper != primal):
        raise ArithmeticError("could not certify exact integer optimum")
    if prices:
        return keep.astype(bool), price
    return keep.astype(bool)


def sustainable(f):
    """Equation (444). True entries constitute one possible permanent schedule."""
    s, m = f.shape
    u = f.ravel()
    v = np.tile(np.arange(m), s)
    value = np.ones(len(u), dtype=np.int64)
    return balance(u, v, value, m).reshape(f.shape)

def traffic(f, fee=None, *, prices=False):
    """Maximize count then minimize annual loans, or price a loan at num/den.

    Keep private slot nodes distinct, permit each to export/import at the
    corresponding common slot hub. There is at most one supply per node.
    """
    s, m = f.shape
    dest = np.arange(s*m)
    start = (f + np.arange(s)[:, None]*m).ravel()
    hubs = s*m + dest % m
    # One import arc per prospective pupil. A double slot can need two.
    pos = np.r_[start, dest, s*m + start % m]
    end = np.r_[dest, hubs, start]
    num, den = fee if fee is not None else (1, s*m+1)
    if num <= 0 or den <= 0:
        raise ValueError("use a positive fee")
    price = np.r_[np.full(len(dest), den, dtype=np.int64),
                  -np.full(len(dest), num, dtype=np.int64), np.zeros(len(dest), dtype=np.int64)]
    keep, potential = balance(pos, end, price, (s+1)*m, prices=True)
    chosen, given, imports = keep.reshape(3, s, m)
    taken = np.bincount(start[imports.ravel()], minlength=s*m).reshape(s, m)
    if (given & (taken > 0)).any() or not np.array_equal(given.sum(axis=0), taken.sum(axis=0)):
        raise ArithmeticError("invalid exchange")
    if prices:
        return chosen, given, taken, potential.reshape(s+1, m)
    return chosen, given, taken


def by_year(f, horizon):
    """Annual maximum at a finite horizon, independent integral max flow.

    Each unit capacity is one named course in one year. Teacher choices at
    each time are free. No assumptions on the future optimal policy.
    """
    if horizon < 0:
        raise ValueError("time runs forward")
    s, m = f.shape
    times = np.arange(horizon)[:, None] * m
    u = (times + f.reshape(1, -1)).ravel()
    v = (times + m + np.tile(np.arange(m), s)).ravel()
    src = (horizon+1)*m
    out = np.arange(m)
    u = np.r_[u, np.full(m, src), out+horizon*m]
    v = np.r_[v, out, np.full(m, src+1)]
    capacity = np.r_[np.ones(horizon*f.size, dtype=np.int32),
                     np.full(2*m, s, dtype=np.int32)]
    mat = coo_matrix((capacity, (u, v)), shape=(src+2, src+2)).tocsr()
    return int(maximum_flow(mat, src, src+1).flow_value)
