"""Finite continuous-time Markov processes with named, auditable channels.

Row convention, Q[i, j] is the sum of rates i -> j. A missing outgoing
channel means a zero rate. An empty outgoing list makes a state absorbing.
"""
from __future__ import annotations

import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path
from types import MappingProxyType
from typing import Iterable, Mapping

import numpy as np
from scipy.linalg import expm


def _label(x) -> str:
    if not isinstance(x, str) or not x.strip():
        raise ValueError(f"expected a nonempty string, got {x!r}")
    return x


def _labels(xs: Iterable[str]) -> tuple[str, ...]:
    if isinstance(xs, (str, bytes)):
        raise ValueError("use a sequence of labels, not a string")
    result = tuple(_label(x) for x in xs)
    if len(result) != len(set(result)):
        raise ValueError(f"duplicate labels {result}")
    return result


def positive(x, *, zero=False) -> float:
    if isinstance(x, (bool, str)) or not isinstance(x, (float, int, np.floating, np.integer)):
        raise ValueError(f"expected a real number, got {x!r}")
    if not math.isfinite(x) or x < 0 or (not zero and x == 0):
        raise ValueError(f"invalid rate, weight or time {x}")
    return float(x)


@dataclass(frozen=True, slots=True)
class Edge:
    source: str
    target: str
    rate: float
    cause: str


@dataclass(frozen=True, slots=True)
class Event:
    """The holding time and the choice among competing channels are separate."""
    t: float
    source: str
    target: str
    cause: str
    wait: float
    rate: float
    total: float
    draw: float

    def record(self) -> dict:
        return {**asdict(self), "choice_probability": self.rate / self.total}


@dataclass(frozen=True, slots=True)
class PathRecord:
    start: str
    horizon: float
    events: tuple[Event, ...]

    @property
    def last(self) -> str:
        return self.events[-1].target if self.events else self.start

    def first(self, states: Iterable[str]) -> float | None:
        target = set(_labels(states))
        if self.start in target:
            return 0.
        return next((e.t for e in self.events if e.target in target), None)


class Chain:
    """Small exact reference network. Does not attach value to any state."""

    def __init__(self, states: Mapping[str, Iterable[str]], edges: Iterable[Edge],
                 start: str, *, name: str = "chain", unit: str = "model time",
                 marks: Mapping[str, Iterable[str]] | None = None):
        self.name = _label(name)
        self.unit = _label(unit)
        self.states = _labels(states.keys())
        self.index = MappingProxyType({s: i for i, s in enumerate(self.states)})
        self.traits = MappingProxyType({s: _labels(states[s]) for s in self.states})
        self.start = self.require(start)
        self.marks = MappingProxyType({
            _label(k): tuple(self.require(x) for x in _labels(xs))
            for k, xs in (marks or {}).items()
        })
        if any(not xs for xs in self.marks.values()):
            raise ValueError("marks cannot be empty")
        outgoing = {s: [] for s in self.states}
        by_key = {}
        q = np.zeros((len(self.states), len(self.states)))
        for e in edges:
            a, b = self.require(e.source), self.require(e.target)
            key = (a, b, _label(e.cause))
            if a == b or key in by_key:
                raise ValueError(f"self transition or duplicate channel {key}")
            e = Edge(a, b, positive(e.rate), e.cause)
            by_key[key] = e
            outgoing[a].append(e)
            q[self.index[a], self.index[b]] += e.rate
        if not np.isfinite(q.sum(axis=1)).all():
            raise ValueError("non-finite exit rates")
        np.fill_diagonal(q, -q.sum(axis=1))
        q.setflags(write=False)
        self.Q = q
        self.by_key = MappingProxyType(by_key)
        self.edges = tuple(by_key.values())
        self.outgoing = MappingProxyType({s: tuple(v) for s, v in outgoing.items()})
        self.sinks = tuple(s for s, v in outgoing.items() if not v)

    def require(self, state: str) -> str:
        if _label(state) not in self.index:
            raise ValueError(f"unknown state {state!r}")
        return state

    def exit_rate(self, state: str) -> float:
        i = self.index[self.require(state)]
        return float(-self.Q[i, i]) or 0.

    @classmethod
    def from_dict(cls, d: dict) -> Chain:
        allowed = {"states", "edges", "start", "name", "unit", "marks"}
        if not {"states", "edges", "start"} <= d.keys() <= allowed:
            raise ValueError(f"invalid network fields {sorted(d)}")
        return cls(**{**d, "edges": [Edge(*spec) for spec in d["edges"]]})

    @classmethod
    def load(cls, path: str | Path) -> Chain:
        def unique(pairs):
            obj = dict(pairs)
            if len(obj) != len(pairs):
                raise ValueError("duplicate key in network JSON")
            return obj
        return cls.from_dict(json.loads(Path(path).read_text(encoding="utf8"),
                                        object_pairs_hook=unique))

    def to_dict(self) -> dict:
        return dict(name=self.name, unit=self.unit, start=self.start,
                    states={s: list(xs) for s, xs in self.traits.items()},
                    marks={k: list(xs) for k, xs in self.marks.items()},
                    edges=[[e.source, e.target, e.rate, e.cause] for e in self.edges])

    def replace(self, edges: Iterable[Edge], name: str | None = None) -> Chain:
        return Chain(self.traits, edges, self.start, unit=self.unit,
                     name=name or self.name, marks=self.marks)

    def stop_at(self, states: Iterable[str]) -> Chain:
        stop = {self.require(x) for x in _labels(states)}
        return self.replace(e for e in self.edges if e.source not in stop)

    def scale(self, factors: Mapping[str, float]) -> Chain:
        """Multiply all channels with a given cause. A zero factor removes them."""
        unknown = set(factors) - {e.cause for e in self.edges}
        if unknown:
            raise ValueError(f"unknown causes {sorted(unknown)}")
        w = {k: positive(v, zero=True) for k, v in factors.items()}
        return self.replace(Edge(e.source, e.target, e.rate*w.get(e.cause, 1.), e.cause)
                            for e in self.edges if w.get(e.cause, 1.) > 0)

    def probabilities(self, t: float, start: str | None = None) -> np.ndarray:
        """Current-state distribution, not the distribution of *ever* hitting."""
        i = self.index[self.start if start is None else self.require(start)]
        p = expm(self.Q*positive(t, zero=True))[i]
        if not np.isfinite(p).all() or abs(p.sum()-1) > 1e-9 or p.min() < -1e-10:
            raise ArithmeticError("matrix exponential failed stochasticity check")
        return p

    def sample(self, horizon: float, rng: np.random.Generator,
               start: str | None = None, *, max_events: int = 1_000_000) -> PathRecord:
        """Direct method on [0, horizon]. No discrete time stepping."""
        h = positive(horizon, zero=True)
        state = initial = self.start if start is None else self.require(start)
        events = []
        t = 0.
        while t < h and self.outgoing[state]:
            total = self.exit_rate(state)
            wait = float(rng.exponential(1. / total))
            if t+wait > h:
                break
            if t+wait <= t:
                raise ArithmeticError("clock resolution exhausted")
            if len(events) >= max_events:
                raise RuntimeError("event budget exceeded, no path was truncated")
            t += wait
            draw = float(rng.random())
            residual = total*draw
            for e in self.outgoing[state]:
                residual -= e.rate
                if residual < 0:
                    break
            events.append(Event(t, state, e.target, e.cause, wait, e.rate, total, draw))
            state = e.target
        return PathRecord(initial, h, tuple(events))

    def log_density(self, path: PathRecord) -> float:
        """Density w.r.t. jump times and discrete channel labels, including censoring.

        Recompute rates under *this* model. The recorded random variates and
        rates describe the generating run and are not observations in this law.
        """
        state, t = self.require(path.start), 0.
        horizon = positive(path.horizon, zero=True)
        logp = 0.
        for jump in path.events:
            if jump.source != state or not t < jump.t <= horizon:
                raise ValueError("invalid order, source or time")
            edge = self.by_key.get((state, jump.target, jump.cause))
            if edge is None:
                return -math.inf
            logp += math.log(edge.rate) - self.exit_rate(state)*(jump.t-t)
            state, t = edge.target, jump.t
        return logp - self.exit_rate(state)*(horizon-t)

    def explain(self, path: PathRecord) -> dict:
        """Full trace with counterfactual alternatives and last censored interval."""
        likelihood = self.log_density(path)
        if not math.isfinite(likelihood):
            raise ValueError("path has an impossible transition")
        transitions = []
        for e in path.events:
            channel = self.by_key[(e.source, e.target, e.cause)]
            if channel.rate != e.rate or self.exit_rate(e.source) != e.total:
                raise ValueError("explain requires a path from this chain")
            choices = [dict(target=c.target, cause=c.cause, rate=c.rate,
                            probability=c.rate/e.total) for c in self.outgoing[e.source]]
            transitions.append({**e.record(), "choices": choices})
        tail = path.horizon - (path.events[-1].t if path.events else 0.)
        return dict(model=self.to_dict(), start=path.start, horizon=path.horizon,
                    events=transitions, last=path.last, log_density=likelihood,
                    first={k: path.first(states) for k, states in self.marks.items()},
                    tail=dict(duration=tail, absorbed=path.last in self.sinks,
                              no_jump_probability=math.exp(-tail*self.exit_rate(path.last))))
