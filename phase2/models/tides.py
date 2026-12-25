"""Harbour opportunity costs (T87), independent finite-state policy search.

A stage is the number of further spring tides needed at one bay. Zero is
active. Nature can report before the work starts and again *after* local
commitments but before central help. The solver only sees event records.
"""
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, product
from typing import NamedTuple


class Tide(NamedTuple):
    early: int
    late: int
    flooded: tuple[int, ...]
    prob: Q


def weather(n: int, p: Q, reports: int, kind: str) -> tuple[Tide, ...]:
    """At most one target or all simultaneously. Calm is known by rescue time."""
    if n < 1 or not (0 < p <= 1) or not 1 <= reports <= n:
        raise ValueError("need bays >= reports >= 1, and 0 < p <= 1")
    if kind == "common":
        cases = [Tide(0, 0, tuple(range(n)), p)]
    elif kind in ("single", "early"):
        if n*p > 1:
            raise ValueError("n*p cannot exceed one for disjoint tides")
        cases = [Tide(int(kind == "early"), i % reports, (i,), p)
                 for i in range(n)]
    else:
        raise ValueError(kind)
    calm = Q(1) - sum(e.prob for e in cases)
    if calm:
        cases.append(Tide(0, -1, (), calm))
    return tuple(cases)


def advance(stages, k, release, guard, flooded):
    """Score this term before changing who can work in the next one."""
    score = stages.count(0) + len(release)
    after = list(stages)
    for i in flooded:
        if stages[i]:
            after[i] -= 1
        elif i in release and guard != i:
            after[i] = k
    return score, tuple(after)


def _subsets(bays):
    for size in range(len(bays)+1):
        yield from combinations(bays, size)


def _linear(rows):
    """Solve the augmented matrix over rationals. Pivoting needed only at zero."""
    n = len(rows)
    for i in range(n):
        j = next(j for j in range(i, n) if rows[j][i])
        rows[i], rows[j] = rows[j], rows[i]
        x = rows[i][i]
        rows[i] = [a/x for a in rows[i]]
        for j in range(i+1, n):
            x = rows[j][i]
            if x:
                for k in range(i+1, n+1):
                    rows[j][k] -= x*rows[i][k]
    v = [None]*n
    for i in reversed(range(n)):
        v[i] = rows[i][-1]-sum(rows[i][j]*v[j] for j in range(i+1, n))
    return tuple(v)


@dataclass(frozen=True)
class Action:
    reward: Q
    next_states: tuple[tuple[int, Q], ...]

    def score(self, values):
        return self.reward + sum(p*values[i] for i, p in self.next_states)


class Season:
    """Independent check of small systems, not used to derive the upper bounds."""

    def __init__(self, n, k, d, cases, helper):
        if n < 1 or k < 1 or d <= 0 or d >= 1:
            raise ValueError("need positive n, k and a real chance to finish")
        self.n, self.k, self.d = n, k, Q(d)
        self.states = tuple(product(range(k+1), repeat=n))
        self.index = {v: i for i, v in enumerate(self.states)}
        groups = defaultdict(lambda: defaultdict(list))
        if sum(e.prob for e in cases) != 1:
            raise ValueError("weather probabilities must sum to 1")
        for e in cases:
            if e.prob <= 0:
                raise ValueError("zero probability terms must be omitted")
            groups[e.early][e.late].append(e)
        self.choices = tuple(
            tuple(self._menu(state, messages, helper) for messages in groups.values())
            for state in self.states
        )

    def _menu(self, state, messages, helper):
        """A menu for one early observation, weighted by its *joint* probability.

        For a given local decision consider all central responders, one bay
        or no bay per late observation. Dispatch to an unaffected bay is
        equivalent to doing nothing. Merge actions with identical outcomes.
        """
        active = tuple(i for i, x in enumerate(state) if not x)
        actions = {}
        for release in _subsets(active):
            possible = []
            for events in messages.values():
                need = {i for e in events for i in e.flooded if i in release}
                possible.append([-1] + (sorted(need) if helper else []))
            for guards in product(*possible):
                count = Q()
                nxt = defaultdict(Q)
                for guard, events in zip(guards, messages.values(), strict=True):
                    for e in events:
                        y, following = advance(state, self.k, release, guard, e.flooded)
                        count += y*e.prob*self.d
                        nxt[self.index[following]] += e.prob*(1-self.d)
                transition = tuple(sorted(nxt.items()))
                actions[transition] = max(count, actions.get(transition, Q()))
        return tuple(Action(y, path) for path, y in actions.items())

    def optimum(self):
        """Exact discounted policy iteration. Return all values and sweep count."""
        values = (Q(),)*len(self.states)
        passes = 0
        while True:
            passes += 1
            rows = []
            for i, menus in enumerate(self.choices):
                row = [Q() for _ in self.states] + [Q()]
                row[i] = Q(1)
                for menu in menus:
                    a = max(menu, key=lambda action: action.score(values))
                    row[-1] += a.reward
                    for j, p in a.next_states:
                        row[j] -= p
                rows.append(row)
            values = _linear(rows)
            if all(v == sum(max(a.score(values) for a in menu) for menu in menus)
                   for v, menus in zip(values, self.choices, strict=True)):
                return values, passes


def theory(n, k, p, d, m, early=False):
    """T87 (492)–(493). Early is the no-helper disjoint-tides experiment."""
    q = (1-d)*p/(d+(1-d)*p)
    penalty = sum(q**j for j in range(1, k+1))
    risky = Q(2)/(1+penalty)
    if early:
        if m or n*p > 1:
            raise ValueError("early warning assumes disjoint tides without outside aid")
        value = n*max(2-n*p, risky)
    else:
        value = 2*m+(n-m)*max(Q(1), risky)
    return penalty, value
