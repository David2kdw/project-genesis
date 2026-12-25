"""Whole schedules on small directed graphs. No flows used (derivation 69).

For a fixed n, each layer is a tuple of n successor bit masks. At each
step a live site can help up to one successor. Of all possible new starts,
no more than the current grant may be used. The ensemble can differ each
year. This module enumerates actual choices, not minimum cuts.
"""
from functools import cache
from itertools import product

Layer = tuple[int, ...]
Schedule = tuple[Layer, ...]


def layers(n: int):
    if not 1 <= n <= 4:
        raise ValueError("only tiny graphs supported")
    yield from product(range(1 << n), repeat=n)


@cache
def reachable(layer: Layer, live: int, gift: int = 0) -> frozenset[int]:
    n = len(layer)
    if not 0 <= live < 1 << n or gift < 0 or any(not 0 <= x < 1 << n for x in layer):
        raise ValueError("invalid live set or gift")
    if not live:
        return frozenset(s for s in range(1 << n) if s.bit_count() <= gift)
    bit = live & -live
    rest = reachable(layer, live ^ bit, gift)
    result = set(rest)
    choices = layer[bit.bit_length()-1]
    for group in rest:
        available = choices & ~group
        while available:
            q = available & -available
            result.add(group | q)
            available ^= q
    return frozenset(result)


@cache
def possible(schedule: Schedule, gifts: tuple[int, ...], live: int) -> tuple[int, ...]:
    """Best number at each separate horizon; allow incompatible histories."""
    if len(schedule) != len(gifts):
        raise ValueError("need one grant per year, including zero")
    if not schedule:
        return live.bit_count(),
    after = reachable(schedule[0], live, gifts[0])
    rows = [possible(schedule[1:], gifts[1:], s) for s in after]
    return (live.bit_count(), *(max(column) for column in zip(*rows, strict=True)))


@cache
def decide(schedule: Schedule, live: int, gift: int) -> int:
    """Use the known links and the *current* grant; consider no later grants."""
    later = (0,)*(len(schedule)-1)
    aim = possible(schedule, (gift, *later), live)[1:]
    for s in sorted(reachable(schedule[0], live, gift)):
        if possible(schedule[1:], later, s) == aim:
            return s
    raise AssertionError("no simultaneously optimal continuation")


def history(schedule: Schedule, gifts: tuple[int, ...], live: int) -> tuple[int, ...]:
    if len(schedule) != len(gifts):
        raise ValueError("need one grant per year, including zero")
    row = [live]
    for j, b in enumerate(gifts):
        live = decide(schedule[j:], live, b)
        row.append(live)
    return tuple(row)


def intervals(schedule: Schedule, full: int):
    return tuple(possible(schedule[j:], (0,)*(len(schedule)-j), full)
                 for j in range(len(schedule)+1))


def forecast(table: tuple[tuple[int, ...], ...], gifts: tuple[int, ...]):
    return tuple(min(table[s][t-s]+sum(gifts[s:t]) for s in range(t+1))
                 for t in range(len(gifts)+1))


def stationary(layer: Layer):
    """Max count of a set which can maintain *that same set* forever."""
    return tuple(max(s.bit_count() for s in range(1 << len(layer))
                     if s in reachable(layer, s, b)) for b in range(len(layer)+1))


def frozen(layer: Layer):
    """All permanent one-to-one appointments, including unused sites."""
    choices = [tuple([0]+[1 << j for j in range(len(layer)) if row & (1 << j)])
               for row in layer]
    for fixed in product(*choices):
        targets = [v for v in fixed if v]
        if len(set(targets)) == len(targets):
            yield fixed


def clear():
    for f in (reachable, possible, decide):
        f.cache_clear()
