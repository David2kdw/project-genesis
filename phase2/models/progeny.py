"""Finite-horizon survival from one waveform on an uncrowded frontier.

Application to a crowded sample is a separate assay on a copy. This code
sums over emission errors and future descendants, not sampled trajectories.
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np

from phase2.models.sweep import BUDGET, Setup, success


def transitions(setup=Setup()):
    if setup.break_descent:
        raise ValueError("Independent descendant trees require actual descent")
    tables = []
    for row, size in enumerate(setup.grid.shape):
        p = setup.local
        r = setup.redraw
        if row == 0 and setup.width_redraw is not None:
            r = setup.width_redraw
        move = np.zeros((size, size))
        if row == 3:
            move[0, 1:] = 1/9
            for i in range(1, 10):
                move[i, 0] = 1/9
                move[i, max(1, i-1)] += 4/9
                move[i, min(9, i+1)] += 4/9
        else:
            for i in range(size):
                move[i, max(0, i-1)] += .5
                move[i, min(size-1, i+1)] += .5
        prob = (1-p-r)*np.eye(size) + p*move + r/size
        if row == 3 and setup.no_reference:
            prob.fill(0)
            prob[:, 0] = 1.
        tables.append(prob)
    return tables


def _average(v, tables):
    """Apply the product transition. Each row of the kernel is an old type."""
    for matrix in tables:
        v = np.tensordot(v, matrix.T, axes=([0], [0]))
    return np.clip(v, 0., 1.)


def _union(p, times):
    with np.errstate(divide="ignore"):
        return -np.expm1(times*np.log1p(-np.clip(p, 0., 1.)))


@lru_cache(None)
def chances(m, n=60, setup=Setup()):
    """For each starting type: any descendant after n cycles, four initial policies.

    no change, one-generation use without copying, one lasting width rewrite,
    or a uniformly random width rewrite at the first emission. Normal stochastic
    variation from the very next successful emitter in all cases.
    """
    if n < 1:
        raise ValueError("Assay length must be positive")
    transition = transitions(setup)
    q = success(m, setup.grid)*setup.transmission
    times = (BUDGET//np.arange(1, BUDGET+1))[:, None, None, None]
    p = np.ones_like(q)
    for _ in range(n-1):
        p = _average(_union(q*p, times), transition)
    raw = _union(q*p, times)
    adjusted = np.broadcast_to(q[11:12, ...], q.shape)
    factors = (raw, _union(adjusted*p, 2),
               np.broadcast_to(raw[11:12, ...], q.shape),
               np.broadcast_to(raw.mean(axis=0, keepdims=True), q.shape))
    aspects = ("normal", "loan", "write", "random")
    data = {}
    for k, v in zip(aspects, factors):
        data[k] = _average(v, transition)
        data[k].setflags(write=False)
    return data
