"""Limit the influence of an exceptional field in a stationary visit survey.

The first observation is at t=0 internally, index 1 to the supplied probe.
Credit slot zero to at most one nonunit gap. An independent random layer
limit replaces many separate surveys. See docs/theory/exceptional-fields.md.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import floor, isqrt, log, sqrt

from .centered import Completed
from .finite import integer
from .horizons import Probe, _bit
from .records import probability


def ratio(budget: int, epsilon: float) -> int:
    """I4l tuning in the small-exception regime, q=2 beyond it.

    Above log(B)/sqrt(B) first-hit surveys alone have the general rate.
    """
    b = integer(budget,"budget",4)
    e = probability(epsilon)
    if not e or e<=log(b)/(b*sqrt(b)):
        return isqrt(b)
    x = log(b)/(e*sqrt(b))
    return min(isqrt(b),max(2,floor(sqrt(x))))


@dataclass(frozen=True, slots=True)
class Layers:
    cap: int
    q: int
    limits: tuple[int,...]
    demand: tuple[int,...]

    def horizon(self, rng) -> int:
        # Survival P(L>=d)=1/d at each permitted d, including d=1.
        i = min(self.cap//2, floor(1./(1.-rng.random())))
        return self.demand[2*i]

    def credit(self, limit: int, next_bit) -> int:
        """Return a credit, consuming successive dates from next_bit."""
        if limit not in self.limits:
            raise ValueError("invalid layer limit")
        through = min(self.cap,2*self.q*limit)
        # With slot zero free, slack = t+1-sum of all earlier demands.
        slack = 1
        unit = 0
        # The first hit can be searched for incrementally. Later hits
        # are already known from observing the preceding gap.
        while slack<=limit:
            if next_bit():
                break
            slack += 1
        while slack<=limit:
            for gap in range(1,through+1):
                if next_bit():
                    break
            if slack==1 and gap==1:
                unit = 1
            d = self.demand[gap]
            if d>limit:
                return unit
            if d>=slack:
                return unit + gap
            slack += gap-d
            # If a gap was censored at the cap it lies in the final
            # layer, whose demand is at least slack before this step.
        return unit


def layers(cap: int, q: int) -> Layers:
    m = integer(cap,"cap",2)
    q = integer(q,"layer ratio",2)
    limits = []
    d = [0,0]
    while len(d)<=m:
        size = len(d)//2
        limits.append(size)
        d.extend([size]*(min(m+1,2*size*q)-len(d)))
    return Layers(m,q,tuple(limits),tuple(d))


class _Incomplete(Exception):
    pass


def sample(budget: int, q: int, probe: Probe, rng) -> Completed:
    b = integer(budget,"budget",4)
    a = layers(isqrt(b),q)
    visits = count = partial = value = 0
    while visits<b:
        start = visits

        def take():
            nonlocal visits
            if visits==b:
                raise _Incomplete()
            visits+=1
            return _bit(probe,count,visits-start)

        try:
            value += a.credit(a.horizon(rng),take)
        except _Incomplete:
            partial = visits-start
            break
        count += 1
    avg = value/count if count else .5
    return Completed(min(1.,avg),avg,visits,count,partial)
