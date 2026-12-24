"""Visitors can arrive in any calendar window. See theory/32.
Count only the occasions when a previously corrected signal goes uncorrected.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as Q
from math import comb


def unique(m, days):
    """Probability only one location matches a given number of true wind bits."""
    if m < 2 or days < 0:
        raise ValueError
    return (1-Q(1, 2**days))**(m-1)


def need(m, target):
    """For a deterministic calendar of old releases unrelated to weather."""
    if m < 2 or not 0 < target < 1:
        raise ValueError
    k = 0
    while unique(m, k) < target:
        k += 1
    return k


def floor_rate(m, target, horizon, marked, listens=None):
    """Any policy, even with coordinated teachers and adaptive listening."""
    if not 0 < target <= 1 or m < 2 or horizon < 1:
        raise ValueError
    listeners = horizon if listens is None else listens
    if not 0 <= listeners <= horizon:
        raise ValueError
    choices = 4 if marked else 1
    count = 0
    best = Q(0)
    for k in range(listeners+1):
        count += comb(listeners, k)*choices**k
        if count >= m*target:
            break
        best += Q(target)-Q(count, m)
    else:
        raise ValueError("target impossible under transcript count alone")
    return best/(horizon*(1+marked))


@dataclass(frozen=True)
class Visit:
    m: int  # windows of the local sky
    horizon: int  # duration of each observation
    r: int  # wind bits per word
    b: int  # days per signal slot
    marked: bool
    words: int = 1
    target: Q = Q(9, 10)

    def __post_init__(self):
        if (self.m < 2 or self.r < 1 or self.b < 1 or
                (self.marked and self.b != 1) or self.period < self.used or self.words < 1 or
                not 0 < self.target <= self.chance):
            raise ValueError("infeasible span, target, or parameters")

    @property
    def used(self):
        return self.words * (self.r + self.b * (1 << self.r))

    @property
    def period(self):
        # Every H consecutive days contain at least one complete frame.
        return self.horizon-self.used+1

    @property
    def heard(self):
        return Q(1) if self.marked else 1-Q(1, 2**self.b)

    @property
    def chance(self):
        return self.heard**self.words * unique(self.m, self.r*self.words)

    @property
    def send(self):
        return Q(self.target)/self.chance

    @property
    def cost(self):
        """Mean uncorrected releases per station and day.

        On an even ring only the even sites ever use the old path.
        A frame is enabled with probability send, independently of weather.
        """
        return self.send*self.words*self.heard/((1+self.marked)*self.period)

    def first_frame(self, day):
        return ((day+self.period-1)//self.period)*self.period

    def start(self, prefix):
        """Offset of selected slot inside an active word (time of first day)."""
        if len(prefix) != self.r or not set(prefix) <= {0, 1}:
            raise ValueError
        n = 0
        for x in prefix:
            n = 2*n+x
        return self.r+n*self.b

    def events(self, read, enabled=True):
        """A teacher can choose an action after seeing today's early wind bit.

        read(i) is the wind on relative day i of one word. Return the
        relative dates on which it neglects to compensate. No look-ahead.
        """
        if not enabled:
            return ()
        s = self.start(tuple(read(j) for j in range(self.r)))
        if self.marked:
            return (s,)
        times = {}
        for day in range(s, s+self.b):
            times.setdefault(read(day), day)
            if len(times) == 2:
                break
        return tuple(times.values())

    def infer(self, event):
        """Decode just one visible date (marked discrepancy or reversal)."""
        if not self.r <= event < self.used//self.words:
            raise ValueError("not a date of the signal part of the frame")
        word = (event-self.r)//self.b
        return tuple((word >> j) & 1 for j in reversed(range(self.r)))


def visible(wind, old_a, old_b, marked):
    """One receiver faces A (normally first) and B. Early=0, late=1."""
    if not 0 <= wind <= 1:
        raise ValueError
    if old_a == old_b:
        return False
    return marked or bool(wind ^ old_b)


def certify(prefixes, reference):
    """No guessing. Return a location only when the reference singles it out."""
    same = [i for i, word in enumerate(prefixes) if tuple(word) == tuple(reference)]
    return same[0] if len(same) == 1 else None


@dataclass(frozen=True)
class Streak:
    """Calendar not needed by the listener. Wait for a homogeneous stretch.

    A teacher with a fresh frame watches successive nonoverlapping groups of
    r. If marked, release without compensation on the last day of the first
    all-early group, among the first tries groups. If silent, allocate another
    tries groups to an all-late release for the opposite neighbor.
    """
    m: int
    horizon: int
    r: int
    tries: int
    marked: bool
    words: int = 1
    target: Q = Q(9, 10)

    def __post_init__(self):
        if (self.m < 2 or self.r < 2 or self.tries < 1 or self.words < 1 or
                self.period < self.used or not 0 < self.target <= self.chance):
            raise ValueError("infeasible span, target, or parameters")

    @property
    def used(self):
        return self.words*self.tries*self.r*(2-self.marked)

    @property
    def period(self):
        return self.horizon-self.used+1

    @property
    def heard(self):
        return 1-(1-Q(1, 2**self.r))**self.tries

    @property
    def chance(self):
        return self.heard**self.words * unique(self.m, (self.r-1)*self.words)

    @property
    def send(self):
        return Q(self.target)/self.chance

    @property
    def cost(self):
        return self.send*self.words*self.heard/((1+self.marked)*self.period)

    def events(self, read, enabled=True):
        """Return dates in a single word. Only observe present and past."""
        times = []
        if enabled:
            for wanted in range(2-self.marked):
                for i in range(wanted*self.tries, (1+wanted)*self.tries):
                    if all(read(i*self.r+j) == wanted for j in range(self.r)):
                        times.append((i+1)*self.r-1)
                        break
        return tuple(times)


def watch(observations, r, words=1):
    """No knowledge of day number, schedule, wind polarity or teacher.

    The input stream consists of (all local cues, visible event).
    A single observer keeps only the current run lengths and a shortlist.
    Returns the address or None. No wrong guesses on admissible input.
    """
    last, lengths, shortlist = None, [], set()
    matched = 0
    for t, (cues, event) in enumerate(observations):
        if last is None:
            shortlist = set(range(len(cues)))
            lengths = [1]*len(cues)
        else:
            lengths = [min(r, n+1) if x == y else 1
                       for n, x, y in zip(lengths, cues, last, strict=True)]
        last = tuple(cues)
        if event and t+1 >= r:
            shortlist = {i for i in shortlist if lengths[i] == r}
            matched += 1
            if matched == words:
                return next(iter(shortlist)) if len(shortlist) == 1 else None
    return None
