"""Retrospective family status at a horizon with enough recorded follow-up."""
from __future__ import annotations
from collections import Counter
from dataclasses import dataclass

from .arrival import Attribution
from .space import History


@dataclass(frozen=True)
class Family:
    root: int
    age: float
    active: int
    pending: int
    visible: int
    started: int
    status: str

    @property
    def viable(self):
        return self.status in ("active","return")


def classify(h: History,frame: Attribution) -> list[Family]:
    """Separate current activation from a pending, successful continuation.

    Requires the horizon to include every possible arrival of a flight
    departing by the frame time. Inspects future events in the simulation.
    """
    end = frame.values["time"]
    margin = h.dynamics.reach/h.dynamics.speed
    if end+margin>h.dynamics.horizon:
        raise ValueError("extend the run to cover all pending arrivals")
    episodes = h.episodes
    roots = [i for i,e in enumerate(episodes) if e.parent<0 and e.start<=end]
    alive = Counter(episodes[i].root for i in frame.active.values())
    seen = Counter(episodes[i].root for i in frame.visible.values())
    starts = Counter(e.root for e in episodes if e.start<=end)
    later = {}
    for e in episodes:
        if e.start>end and e.root in starts:
            later.setdefault(e.root,e.start)
    pending = Counter()
    success = {}
    for a in h.attempts:
        if a.kind=="relay" and a.arrival is not None and a.depart<=end<a.arrival:
            r = episodes[a.parent].root
            pending[r] += 1
            if a.arrival>end+margin+1.e-8 or a.outcome=="flight":
                raise ArithmeticError("flight horizon error")
            if a.outcome=="accepted":
                success[r] = min(a.arrival,success.get(r,a.arrival))
    result = []
    for i in roots:
        if alive[i]:
            state = "active"
        else:
            if success.get(i)!=later.get(i):
                raise ArithmeticError("future restart cannot be explained by a flight")
            state = "return" if i in success else "failed" if pending[i] else "ended"
        result.append(Family(i,end-episodes[i].start,alive[i],pending[i],seen[i],starts[i],state))
    return result
