"""A finite family of mechanical probing laws. See note 13.

Array form of an emitter: width index w-1, signed initial deflection offset
by its maximum absolute index, decay index, reference index (0 if absent).
The local target and the sign of the sensor are never inherited.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

import numpy as np

RESOLUTION = 1 << 20
BUDGET = 24
HIGH = 1024


@dataclass(frozen=True)
class Grid:
    amp_den: int = 32
    decay_den: int = 16

    def __post_init__(self):
        if not 2 <= self.amp_den <= 128 or not 1 <= self.decay_den <= 128:
            raise ValueError("Unsupported deflection grid")

    @property
    def center(self):
        return self.amp_den // 2

    @property
    def shape(self):
        return BUDGET, 2*self.center+1, self.decay_den+1, 10

    def blank(self, k):
        key = np.array([0, self.center, 0, 0], dtype=np.int16)
        return np.repeat(key[:, None], k, axis=1)

    def ideal(self, k, hand=1):
        if self.amp_den % 4 or self.decay_den % 2 or abs(hand) != 1:
            raise ValueError("Dyadic controller not in grid")
        key = np.array([11, self.center+hand*(self.amp_den//4),
                        self.decay_den//2, 1 if hand == 1 else 9], dtype=np.int16)
        return np.repeat(key[:, None], k, axis=1)


BASE = Grid()
OFF = Grid(33, 31)


def _valid_levels(m):
    if m < 2 or m > HIGH or m & (m-1):
        raise ValueError("Use powers of two from 2 to 1024")


def track(key, m, j, flip, grid=BASE, after_motor=False):
    """A direct trial. Return probed positions after each kick and the final guess.

    Units of position are RESOLUTION**-1. after_motor=True makes a reference
    at the lower edge sense the direction of the mounted actuator itself.
    """
    _valid_levels(m)
    w, a, b, c = map(int, key)
    if not all(0 <= i < s for i, s in zip((w, a, b, c), grid.shape)):
        raise ValueError("Invalid emitter")
    if not 0 <= j < m or flip not in (0, 1):
        raise ValueError("Invalid hidden state")
    q = RESOLUTION
    theta = (2*j+1)*q//(2*m)
    sign = (a > grid.center) - (a < grid.center)
    v = abs(a-grid.center)*q//grid.amp_den
    ref = 0
    if w > 0 and c:
        w -= 1
        if after_motor:
            ref = flip ^ int(sign < 0)
        else:
            ref = int(theta <= (c-1)*q//8) ^ flip
    x = q//2
    positions = [x]
    for _ in range(w):
        bit = int(theta <= x) ^ flip ^ ref
        x = min(q, max(0, x + sign*(1-2*bit)*v))
        v = v*b//grid.decay_den
        positions.append(x)
    return positions, min(m-1, m*x//q)


@lru_cache(None)
def success(m, grid=BASE):
    """Exact success fractions for all waveforms at a power-of-two resolution.

    After a reference, the effective polarity simply depends on which side
    of the reference the target is on. Compute both signs of every trajectory,
    then use prefix sums over the target positions for all reference points.
    """
    _valid_levels(m)
    q = RESOLUTION
    theta = np.arange(1, 2*m, 2, dtype=np.int32)*(q//(2*m))
    _, na, nb, _ = grid.shape
    x = np.full((na, nb, m), q//2, np.int32)
    amp = np.arange(-grid.center, grid.center+1, dtype=np.int32)[:, None, None]
    decay = np.arange(nb, dtype=np.int32)[None, :, None]
    v = np.abs(amp)*q//grid.amp_den
    count = np.empty(grid.shape, dtype=np.int32)
    count[0, :, :, 1:] = 2  # no time for the reference
    ix = np.searchsorted(theta, np.arange(9)*q//8, side="right")
    target = np.arange(m, dtype=np.int32)
    pre = np.zeros((na, nb, m+1), dtype=np.int32)
    for kicks in range(BUDGET):
        good = np.minimum(x*m//q, m-1) == target
        n = good.sum(axis=2, dtype=np.int32)
        count[kicks, :, :, 0] = n + n[::-1, :]
        if kicks+1 == BUDGET:
            break
        np.cumsum(good, 2, dtype=np.int32, out=pre[:, :, 1:])
        count[kicks+1, :, :, 1:] = 2*(n[:, :, None] - pre[:, :, ix]
                                      + pre[::-1, :, ix])
        delta = np.sign(amp)*v
        x = np.clip(x + np.where(theta <= x, -delta, delta), 0, q)
        v = v*decay//grid.decay_den
    if count.min() < 0 or count.max() > 2*m:
        raise ArithmeticError("Invalid trajectory count")
    result = count.astype(float)/(2*m)
    result.setflags(write=False)
    return result


@dataclass(frozen=True)
class Setup:
    capacity: int = 2048
    local: float = .08
    redraw: float = .005
    width_redraw: float | None = None
    grid: Grid = BASE
    break_descent: bool = False
    no_reference: bool = False
    transmission: float = 1.

    def __post_init__(self):
        if (self.capacity < 1 or self.local < 0 or self.redraw < 0
                or self.local+self.redraw > 1 or not 0 <= self.transmission <= 1):
            raise ValueError("Invalid setup")
        if self.width_redraw is not None and not 0 <= self.width_redraw <= 1-self.local:
            raise ValueError("Invalid width redraw probability")


def perturb(x, setup, rng):
    """One imperfect new emitter per successful source, before the launches.

    The local transition of each coordinate is symmetric. For the reference,
    absence -> one uniformly chosen location. Each location -> absence with
    probability 1/9, else a nearest neighbor with clipping at either end.
    """
    y = x.copy()
    u = rng.random(x.shape)
    for row, size in enumerate(setup.grid.shape):
        a = y[row]
        active = u[row] < setup.local
        if row < 3:
            a += (active.astype(np.int16)
                  - 2*(u[row] < .5*setup.local).astype(np.int16))
            np.clip(a, 0, size-1, out=a)
        elif setup.local:
            score = u[row]/setup.local
            shift = np.where(score < 5/9, -1, 1)
            evolved = np.where(a == 0, 1+np.floor(9*score),
                               np.where(score < 1/9, 0, np.clip(a+shift, 1, 9)))
            a[active] = evolved[active]
        redraw = setup.width_redraw if row == 0 and setup.width_redraw is not None else setup.redraw
        new = u[row] >= 1.-redraw
        a[new] = rng.integers(0, size, int(new.sum()), dtype=np.int16)
    if setup.no_reference:
        y[3] = 0
    return y


def generation(x, m, setup, rng, *, width=None, inherit_width=True):
    """Return selected emitters, # attempted, # successful before the capacity cap.

    One emitter launches floor(BUDGET/w) identical pulses to independent places.
    If flooded, the reachable frontier retains a uniform subset of successes.
    """
    if x.shape[1] == 0:
        return x, 0, 0
    y = perturb(x, setup, rng)
    if width is not None:
        if not 1 <= width <= BUDGET:
            raise ValueError("Invalid pulse width")
        old_width = y[0].copy()
        y[0] = width-1
    attempts = BUDGET//(y[0]+1)
    p = success(m, setup.grid)[tuple(y)] * setup.transmission
    counts = rng.binomial(attempts, p)
    total = int(counts.sum())
    if width is not None and not inherit_width:
        y[0] = old_width
    if setup.break_descent:
        # Same number of new emitters. Inherit from arbitrary senders, ignoring
        # who actually supplied successful pulses. A counterfactual redistribution.
        cols = rng.integers(0, y.shape[1], min(total, setup.capacity))
        selected = y[:, cols]
    elif total > setup.capacity:
        ix = rng.choice(total, setup.capacity, replace=False)
        selected = y[:, np.searchsorted(counts.cumsum(), ix, side="right")]
    else:
        selected = np.repeat(y, counts, axis=1)
    return selected, int(attempts.sum()), total


def diagnostic(x, grid=BASE):
    """Cost-free measurements on copies, no extra perturbation or loss."""
    if x.shape[1] == 0:
        return None
    y = x.copy()
    width = x[0]+1
    r = (BUDGET//width)*success(HIGH, grid)[tuple(x)]
    y[0] = 11
    given = 2*success(HIGH, grid)[tuple(y)]
    return dict(emitters=x.shape[1], mean_width=width.mean(),
                short=(width == 1).mean(), dozen=(width == 12).mean(),
                reference=(x[3] > 0).mean(), positive=(x[1] > grid.center).mean(),
                ready=(r > 1).mean(), latent=(given > 1).mean(),
                potential=r.mean(), with_dozen=given.mean())
