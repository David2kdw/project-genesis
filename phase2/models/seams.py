"""The two sheets and the learner underneath.

A controller can only see four nearby ports. Evolution sees the net return
on chosen moves. Posterior calculations used by the evaluator are separate.
See notes 21 and 22 for the model, controls and theoretical bounds.
"""
from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations_with_replacement, product

import numpy as np

# One local window: timing of the first flash (- or +), or no contrast (0).
# Include every monomial up to degree 2, with no special privilege for signs,
# products across a seam, or either spatial direction.
PORTS = np.array(list(product((-1, 0, 1), repeat=4)), dtype=np.int16)
TERMS = list(combinations_with_replacement(range(4), 2))
FEATURES = np.column_stack([
    np.ones(len(PORTS), dtype=np.int16), PORTS,
    *(PORTS[:, i] * PORTS[:, j] for i, j in TERMS)
])
WIDTH = FEATURES.shape[1]
YES, NO, ECHO = 2*WIDTH, 2*WIDTH+1, 2*WIDTH+2
DIM = ECHO + 1
LIMIT = 8


def blank(size=1):
    """A direct move at a random position. No use of probe results."""
    weights = np.zeros((size, DIM), dtype=np.int16)
    weights[:, WIDTH] = -1
    return weights


def pair():
    """Two constructed policies with identical acts in the one-seam world."""
    w = blank(2)
    cross = 5 + TERMS.index((1, 2))
    w[:, cross] = -2
    w[:, WIDTH] = [1, 0]
    w[:, WIDTH + cross] = [-1, -2]
    w[1, ECHO] = 1
    w[:, YES] = 1
    w[:, NO] = -1
    return w


def score_tables(w):
    w = np.asarray(w)
    if (w.ndim != 2 or w.shape[1] != DIM or w.dtype.kind != "i"
            or w.min() < -LIMIT or w.max() > LIMIT):
        raise ValueError("expected a bounded integer controller matrix")
    # Each score is in [-120,120], excluding a single adjustment in [-8,8].
    a, b = (block @ FEATURES.T for block in np.split(
        w[:, :2*WIDTH].astype(np.int16), 2, axis=1))
    return a, b


@dataclass(frozen=True)
class Boards:
    light: np.ndarray       # (days, n+1), in physical order
    target: np.ndarray      # correct position (0-based, in physical order)
    order: np.ndarray       # ties resolve in this order
    kind: str = "seam"      # specifies the sampling law, invisible to controller
    options: np.ndarray | None = None  # only used to score paired challenges

    def codes(self):
        p = np.pad(self.light.astype(np.int16), ((0, 0), (1, 1))) + 1
        index = ((p[:, :-3]*3 + p[:, 1:-2])*3 + p[:, 2:-1])*3 + p[:, 3:]
        return np.take_along_axis(index, self.order, axis=1)

    def truth(self):
        """Position of the correct answer *after* reordering by priority."""
        return np.argmax(self.order == self.target[:, None], axis=1)

    def posterior(self):
        """Only for comparison after learning. All options are equiprobable."""
        days, n = self.order.shape
        if self.kind == "seam":
            left = self.light[:, 0, None]
            port = np.arange(n + 1)
            lo = np.max(np.where(self.light == left, port, -1), axis=1)
            hi = np.min(np.where(self.light == -left, port, n+1), axis=1)
            if np.any(lo >= hi):
                raise ValueError("not a one-seam history")
            mask = (self.order >= lo[:, None]) & (self.order < hi[:, None])
        elif self.kind == "yoked":
            mask = np.ones((days, n), bool)
        elif self.kind in ("blur", "two"):
            mask = (self.order[:, :, None] == self.options[:, None, :]).any(axis=2)
        else:
            raise ValueError(self.kind)
        return mask / mask.sum(axis=1, keepdims=True)


def flashes(target, sign, n):
    return np.where(np.arange(n+1) <= target[:, None],
                    sign[:, None], -sign[:, None]).astype(np.int8)


def boards(rng, days, n=16, q=0.5, kind="seam"):
    """Every day has a fresh target and independent timing convention.

    The same draw schedule gives paired visibility and yoked controls. Trial
    scores expose no posterior or target information to the decision rule.
    """
    if days < 1 or n < 2 or not 0 <= q <= 1:
        raise ValueError("invalid number of days, width or visibility")
    sign = 1 - 2*rng.integers(2, size=days)
    # Break ties before observing the world. No geometric priority is inherited.
    order = rng.permuted(np.tile(np.arange(n), (days, 1)), axis=1)
    options = None
    if kind in ("seam", "yoked"):
        j = rng.integers(n, size=days)
        unrelated = rng.integers(n, size=days)
        visible = rng.random((days, n-1)) < q
        light = flashes(j if kind == "seam" else unrelated, sign, n)
        light[:, 1:n] *= visible
    elif kind in ("blur", "two"):
        if kind == "two" and (n < 6 or n % 2):
            raise ValueError("two separated seams need even n >= 6")
        if kind == "blur":
            first = rng.integers(n-1, size=days)
            second = first + 1
        else:
            first = rng.integers(n//2, size=days)
            second = first + n//2
        options = np.column_stack([first, second])
        j = np.where(rng.integers(2, size=days), first, second)
        light = flashes(first, sign, n)
        if kind == "blur":
            light[np.arange(days), second] = 0
        else:
            light[np.arange(n+1) > second[:, None]] *= -1
    else:
        raise ValueError(kind)
    return Boards(light, j, order, kind, options)


@dataclass(frozen=True)
class Decisions:
    direct: np.ndarray      # best direct move before a possible test
    test: np.ndarray        # where the test would be
    ask: np.ndarray         # was a test actually ordered?
    positive: np.ndarray    # final decision if the test found the opening
    negative: np.ndarray    # final decision if the test missed it


def choose(w, codes, *, echo=True, allow=True):
    """Choose using only the port timings in priority order.

    First two axes of each returned array are controller and day. The indices
    refer to the board's priority order. A local test modifies only the score
    attached to direct action at the tested point. Other scores survive.
    """
    a, b = score_tables(w)
    direct = a[:, codes]
    test = b[:, codes]
    i = direct.argmax(axis=2)
    j = test.argmax(axis=2)
    loc = (np.arange(len(w))[:, None], np.arange(len(codes)))
    high = direct[(*loc, i)]
    trial = test[(*loc, j)]
    if echo:
        ties = (direct == high[:, :, None]).sum(axis=2) > 1
        trial = trial + w[:, ECHO, None]*ties
    ask = (trial > high) & allow
    old = direct[(*loc, j)]
    direct[(*loc, j)] = old + w[:, YES, None]
    positive = direct.argmax(axis=2)
    direct[(*loc, j)] = old + w[:, NO, None]
    negative = direct.argmax(axis=2)
    return Decisions(i, j, ask, np.where(ask, positive, i),
                     np.where(ask, negative, i))


def earned(actions, truth, fee=3):
    """Net score per controller. Correct full lift pays 16, each test costs fee."""
    hit = actions.test == truth
    correct = np.where(hit, actions.positive, actions.negative) == truth
    return 16*correct.sum(axis=1) - fee*actions.ask.sum(axis=1)


def check(actions, posterior, fee=3):
    """Conditional expectations given the actual visible pattern and tie order."""
    def chance(i):
        return posterior[np.arange(len(posterior)), i]

    a = actions
    # If the chosen test is correct, the positive response must point at
    # that same location. Otherwise only the negative response can succeed.
    yes = chance(a.test)*(a.positive == a.test)
    no = chance(a.negative)*(a.negative != a.test)
    success = yes + no
    cost = a.ask * (fee/16)
    passive = posterior.max(axis=1)
    informed = passive + np.maximum(np.minimum(1-passive, passive) - fee/16, 0)
    return dict(hit=success, ask=a.ask, net=success-cost,
                untested=chance(a.direct), gain=success-cost-chance(a.direct),
                over_passive=success-cost-passive, regret=informed-success+cost)


def oracle(n, q, fee=3):
    """Average over all possible distances between the last/first clear ports."""
    if n < 2 or not 0 <= q <= 1 or fee < 0:
        raise ValueError("invalid size, visibility or fee")
    d = np.arange(1, n+1)
    mass = d/n*(1-q)**(d-1)*(2*q+(n-1-d)*q*q)
    mass[-1] = (1-q)**(n-1)
    extra = np.where(d > 1, 1/d, 0)
    return dict(d=d, mass=mass, passive=mass @ (1/d),
                ask=mass @ (extra > fee/16),
                gain=mass @ np.maximum(extra-fee/16, 0))


@dataclass(frozen=True)
class School:
    n: int = 16
    days: int = 32
    cohort: int = 32
    parents: int = 8
    q: float = 0.5
    fee: float = 3
    echo: bool = False
    allow: bool = True
    kind: str = "seam"
    linear: bool = False
    neutral: bool = False
    relative: bool = False
    linked: bool = False

    def __post_init__(self):
        if not 1 <= self.parents < self.cohort or self.cohort % self.parents:
            raise ValueError("need an integer number of copies")
        if self.n < 2 or self.days < 1 or self.kind not in ("seam", "yoked"):
            raise ValueError("invalid training environment")
        if not 0 <= self.q <= 1 or not 0 <= self.fee <= 16:
            raise ValueError("invalid visibility or test cost")


def copies(rng, survivors, setting):
    """Retain parents and try variant copies. Locations of mutations are paired."""
    kids = np.tile(survivors, (setting.cohort // setting.parents - 1, 1))
    count = len(kids)
    index = np.arange(count)
    # Each copy mutates at one coordinate, with a 1/4 chance of a second
    # independent change. Edits can cancel or clip at the boundary.
    for repeat in (False, True):
        col = rng.integers(DIM, size=count)
        jump = rng.choice([-4, -2, -1, -1, 1, 1, 2, 4], size=count)
        if repeat:
            jump *= rng.integers(4, size=count) == 0
        kids[index, col] += jump
    all_w = np.vstack([survivors, kids])
    if setting.linear:
        all_w[:, 5:WIDTH] = 0
        all_w[:, WIDTH+5:2*WIDTH] = 0
    if setting.relative:
        # Global reversal of the timing convention changes no local score.
        all_w[:, 1:5] = 0
        all_w[:, WIDTH+1:WIDTH+5] = 0
    if setting.linked:
        # Allow a different threshold but not a separate set of features.
        all_w[:, WIDTH+1:2*WIDTH] = all_w[:, 1:WIDTH]
    # The inaudible variant retains its latent echo weight. We never evaluate
    # this weight in its competitions. Cost and efficacy are not written back.
    return np.clip(all_w, -LIMIT, LIMIT)


def season(rng, start, setting, rounds):
    """Elitist evolutionary search. The only scalar evaluated is realized return."""
    w = start
    for _ in range(rounds):
        w = copies(rng, w, setting)
        places = boards(rng, setting.days, setting.n, setting.q, setting.kind)
        a = choose(w, places.codes(), echo=setting.echo, allow=setting.allow)
        scores = earned(a, places.truth(), setting.fee)
        order = rng.permutation(len(w))
        if not setting.neutral:
            order = order[(-scores[order]).argsort(kind="stable")]
        w = w[order[:setting.parents]]
    return w


def representative(rng, survivors, setting, days=256):
    """One more competition at home, no mutation or access to the exam."""
    sample = boards(rng, days, setting.n, setting.q, setting.kind)
    a = choose(survivors, sample.codes(), echo=setting.echo, allow=setting.allow)
    scores = earned(a, sample.truth(), setting.fee)
    order = rng.permutation(len(survivors))
    if not setting.neutral:
        order = order[(-scores[order]).argsort(kind="stable")]
    return survivors[order[0]].copy()
