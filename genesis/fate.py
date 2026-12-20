"""First passage with competing losses, and Doob transforms of jump rates."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

import numpy as np
from scipy.linalg import expm, solve

from .chain import Chain, Edge, _labels, positive


def _can_hit(chain: Chain, target: tuple[str, ...]) -> set[str]:
    """Reverse reachability, including the target itself."""
    incoming = {s: set() for s in chain.states}
    for e in chain.edges:
        incoming[e.target].add(e.source)
    seen = set(target)
    stack = list(target)
    while stack:
        for s in incoming[stack.pop()] - seen:
            stack.append(s)
            seen.add(s)
    return seen


@dataclass(frozen=True, slots=True)
class Passage:
    """Time is conditional on a hit by the deadline, including mass at zero."""
    by_deadline: float
    eventual: float
    mean_if_hit: float | None


class FirstPassage:
    """Stop on the first visit. Other closed classes have hit probability zero."""

    def __init__(self, chain: Chain, target: Iterable[str]):
        self.target = _labels(target)
        if not self.target:
            raise ValueError("target must contain at least one state")
        self.chain = chain.stop_at(self.target)
        self._hit = np.array([s in self.target for s in chain.states], dtype=bool)
        reachable = _can_hit(self.chain, self.target)
        self.dead = tuple(s for s in chain.states if s not in reachable)
        live = np.array([s in reachable for s in chain.states]) & ~self._hit
        p = self._hit.astype(float)
        q = self.chain.Q
        if live.any():
            b = q[np.ix_(live, self._hit)].sum(axis=1)
            p[live] = solve(-q[np.ix_(live, live)], b)
            if p[live].min() <= 0 or p.max() > 1+1e-10:
                raise ArithmeticError("unreliable hitting-probability solve")
            p = p.clip(0., 1.)
        p.setflags(write=False)
        self.prob = p

    def _start(self, start: str | None) -> int:
        c = self.chain
        return c.index[c.start if start is None else c.require(start)]

    def eventual(self, start: str | None = None) -> float:
        return float(self.prob[self._start(start)])

    def by(self, t: float, start: str | None = None) -> float:
        return float(self.chain.probabilities(t, start)[self._hit].sum())

    def passage(self, t: float, start: str | None = None) -> Passage:
        t = positive(t, zero=True)
        i = self._start(start)
        p = float(self.prob[i])
        if self._hit[i]:
            return Passage(1., 1., 0.)
        if p == 0. or t == 0.:
            return Passage(0., p, None)
        # exp([[Q, b], [0, 0]] t) has last column integral_0^t exp(Qs)b ds.
        # b is the indicator vector of the stopped mark.
        q = self.chain.Q
        aug = np.zeros((len(q)+1, len(q)+1))
        aug[:-1, :-1] = q
        aug[:-1, -1] = self._hit
        row = expm(aug*t)[i]
        f = float(row[:-1][self._hit].sum())
        if not (0. < f <= p+1e-9):
            raise ArithmeticError("unresolved finite-time probability")
        mean = t - float(row[-1])/f
        if not -1e-9 <= mean <= t+1e-9:
            raise ArithmeticError("invalid first-passage mean")
        return Passage(f, p, max(mean, 0.))

    def _transform(self, h: np.ndarray, label: str) -> Chain:
        c = self.chain
        if h[c.index[c.start]] <= 0:
            raise ValueError("conditioned event impossible from start")
        channels = []
        for e in c.edges:
            a, b = h[c.index[e.source]], h[c.index[e.target]]
            if a > 0 and b > 0:
                channels.append(Edge(e.source, e.target, e.rate * float(b/a), e.cause))
        out = c.replace(channels, label)
        relevant = h > 0
        if not np.allclose(out.Q.diagonal()[relevant], c.Q.diagonal()[relevant],
                           rtol=2e-10, atol=0):
            raise ArithmeticError("transform changed exit rates")
        return out

    def tilt(self, odds: float) -> Chain:
        """Multiply eventual hit odds by a positive factor, stop at first hit."""
        k = positive(odds)
        h = (1. - self.prob) + k*self.prob
        return self._transform(h, f"{self.chain.name}, odds x{k:g}")

    def conditioned(self) -> Chain:
        """Process conditioned on eventual arrival from the chain's start.

        Zero-probability states become isolated and cannot be used as new starts.
        A finite deadline still needs to be imposed separately.
        """
        return self._transform(self.prob, f"{self.chain.name}, given eventual arrival")


@dataclass(frozen=True, slots=True)
class Paths:
    end: np.ndarray
    hit_time: np.ndarray
    predecessor: np.ndarray
    jumps: np.ndarray


def uniformized(passage: FirstPassage, t: float, n: int, rng: np.random.Generator,
                *, start: str | None = None, max_ticks: int = 1_000_000) -> Paths:
    """Independent batched sampler by uniformization, with virtual self events.

    Returned hit_time is +infinity for all trajectories without a hit by t.
    The predecessor is a state index, -1 for no observed entering transition.
    """
    if not isinstance(n, (int, np.integer)) or isinstance(n, bool) or n <= 0:
        raise ValueError("n must be a positive integer")
    horizon = positive(t, zero=True)
    q = passage.chain.Q
    speed = float(-q.diagonal().min())
    state = np.full(n, passage._start(start), dtype=np.int32)
    hit_time = np.where(passage._hit[state], 0., np.inf)
    pred = np.full(n, -1, dtype=np.int32)
    jumps = np.zeros(n, dtype=np.int32)
    result = Paths(state, hit_time, pred, jumps)
    if speed == 0 or t == 0:
        return result
    cdf = np.cumsum(np.eye(len(q)) + q/speed, axis=1)
    cdf[:, -1] = 1.
    elapsed = np.zeros(n)
    live = np.flatnonzero(q.diagonal()[state] < 0.)
    ticks = 0
    while len(live):
        ticks += 1
        if ticks > max_ticks:
            raise RuntimeError("uniformization budget exceeded")
        elapsed[live] += rng.exponential(1./speed, len(live))
        live = live[elapsed[live] <= horizon]
        old = state[live]
        draw = rng.random((len(live), 1))
        new = (draw >= cdf[old]).sum(axis=1)
        arrived = passage._hit[new]
        hit_time[live[arrived]] = elapsed[live[arrived]]
        pred[live[arrived]] = old[arrived]
        jumps[live] += (old != new)
        state[live] = new
        live = live[q.diagonal()[new] < 0.]
    return result
