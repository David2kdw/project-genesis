"""Clock repairs below two other clocks. See theory/30 and 31.

Rows index physical depth, not elapsed time. Each row introduces new local
students continuously observing an early sky and the order of two signals.
An integer date means correction begins then, infinity that it never does.
"""
from __future__ import annotations

from math import inf
from random import Random

MODES = ("which", "mixed", "silent")


def rule60(bits):
    """Comparison case only. This function is NOT called by the simulator."""
    return tuple(left ^ right for left, right in zip(bits[-1:]+bits[:-1], bits))


def by_waits(dates, waits, lag):
    """Known indicator of mixed days. Count L from 1, a single mixed day."""
    if len(waits) != len(dates) or lag < 1 or not all(w >= 1 for w in waits):
        raise ValueError
    out = []
    for i, later in enumerate(dates):
        a, b = sorted((dates[i-1], later))
        final = a+waits[i]-1
        out.append(final+lag if final < b else inf)
    return tuple(out)


def observer(trials, m, mode):
    """Literal student. No access to weather, true address or change dates.

    Trials are (day, local bits, reversed order?, marker). Markers are
    "A", "B" (which clock alone has been corrected), "mixed" (one of the
    two), or None. Returns day of last evidence, index and orientation.
    In a silent regime the first reversal opens the admissible record and
    *only* a later reversal can certify an answer.
    """
    if mode not in MODES or m < 2:
        raise ValueError
    options = {(j, sign) for j in range(m) for sign in (0, 1)}
    started = False
    for day, cues, reversal, marker in trials:
        if mode == "silent":
            started = started or reversal
            if not started:
                continue
        elif marker is None:
            continue
        if mode == "which":
            if marker not in ("A", "B"):
                raise ValueError("must identify which clock")
            options = {(j, s) for j, s in options if s == (marker == "A")}
        options = {(j, s) for j, s in options if cues[j] ^ s == reversal}
        if not options:
            # Earlier evidence already refuted and no further reversals
            # are possible on a valid one-spell input.
            return
        if len(options) == 1 and (mode != "silent" or reversal):
            j, s = next(iter(options))
            return day, j, s


def learned_on(a, b, mode, full, false_bits, weather):
    """Simulate the student by removing impossible locations all at once.

    relabel the candidates by putting the true one first. Each set bit
    among m-1 indicates a false reading differs from that day's weather.
    The *simulator* uses this symmetry, the student need not know it.
    Only call with finite evidence time a.s. or a finite comparison.
    """
    day, end = (a, b) if a <= b else (b, a)
    agree = full if mode == "which" else 0
    differ = 0
    silent = mode == "silent"
    started = not silent
    while day < end:
        can_close = not silent or weather(day) ^ (a < b)
        if started or can_close:
            started = True
            mask = false_bits(day)
            agree |= full ^ mask
            differ |= mask
            if agree == differ == full and can_close:
                return day
        day += 1
    return inf


class Atmosphere:
    """One global weather history. Each new layer draws its own decoys.

    The location of the true bit and ordering of false bits can be locally
    permuted without changing the time of identification. Marginally all
    readings are iid in time, mutually independent and fair before labels.
    """
    def __init__(self, seed, m, p, mode, lag):
        if mode not in MODES or m < 2 or not 0 <= p <= 1 or lag < 1:
            raise ValueError
        self.p, self.mode, self.lag = p, mode, lag
        self.m, self.full = m, (1 << (m-1))-1
        self.rng = Random(seed)
        self.days = {}
        self.common = {}

    def weather(self, day):
        if day not in self.days:
            self.days[day] = self.rng.getrandbits(1)
        return self.days[day]

    def local_sky(self, day):
        return self.rng.getrandbits(self.m-1)

    def layer_sky(self, day):
        if day not in self.common:
            self.common[day] = self.rng.getrandbits(self.m-1)
        return self.common[day]

    def next_row(self, dates):
        """One independent decision to use private decoys per student."""
        self.common.clear()
        local, common = self.local_sky, self.layer_sky
        weather = self.weather
        out, finite_spells = [], 0
        for i, b in enumerate(dates):
            a = dates[i-1]
            if a == b:
                out.append(inf)
                continue
            sky = local if self.rng.random() < self.p else common
            day = learned_on(a, b, self.mode, self.full, sky, weather)
            out.append(day+self.lag)
            finite_spells += day < inf and max(a, b) < inf
        return tuple(out), finite_spells

    def history(self, initial, depth):
        """Yield (new dates, count learned through a finite mixed spell)."""
        if (depth < 1 or len(initial) < 2 or
                any(t != inf and (not isinstance(t, int) or t < 0) for t in initial)):
            raise ValueError
        dates = tuple(initial)
        for _ in range(depth):
            dates, finite_spells = self.next_row(dates)
            yield dates, finite_spells
            if min(dates) == inf:
                break


def ending(initial, shortest=1, lag=2):
    """Force extinction on a marked ring for any admissible starting dates.

    Yield actual, not normalized, (waiting times, resulting dates).
    Requires all integer waits from h through (2w+1)h possible, where
    h=shortest. The construction itself uses only multiples of h.
    No assertion about typical time to extinction is made.
    """
    dates = tuple(initial)
    w, h = len(dates), shortest
    if (h < 1 or lag < 1 or w < 2 or
            any(t != inf and (not isinstance(t, int) or t < 0) for t in dates)):
        raise ValueError
    if min(dates) == inf:
        return
    pairs = [sorted((dates[i-1], b)) for i, b in enumerate(dates)]
    able = [(a, i) for i, (a, b) in enumerate(pairs) if a < inf and a+h <= b]
    if not able:
        waits = (h,)*w
        yield waits, by_waits(dates, waits, lag)
        return
    _, start = min(able)

    def advance(waits):
        # Waits are given in units of h, starting at the unique leader.
        nonlocal dates
        daily = tuple(h*waits[(j-start) % w] for j in range(w))
        dates = by_waits(dates, daily, lag)
        return daily, dates

    yield advance([1]+[2]*(w-1))
    # Expand the wedge, offset j=0 on the left edge stays at the leader.
    for r in range(1, w):
        waits = [1]*(r+1)+[2]*(w-r-1)
        if r >= 3:
            # Offsets on the inside will be w-r+3,...,w,2w-r+3.
            waits[1] = 1+w-r+3
            waits[r-1] = 1+2*w-r+3
        if r == w-1 and w >= 3:
            # Break the tie between the two edges just before they wrap.
            waits[r] = 2
        yield advance(waits)
    if w == 2:
        yield advance([1, 1])
        return
    # Every neighboring pair now has a finite earlier member and a
    # gap of at least h. Next all dates are finite in a band of width 2wh.
    yield advance([1]*w)
    yield advance([2*w+1]*w)
