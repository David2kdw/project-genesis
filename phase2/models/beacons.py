"""T88. Payoff circle, one-way observation path, three independent local types.

Rules are for a cautious local decision only. At the first site the only
actions are WAIT and OPEN. Elsewhere the bits of a rule specify actions
following a dark (bit zero) or bright (bit one) reading. The order of
monotone rules is WAIT < BRIGHT < OPEN. DARK is allowed in the audit.
"""
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product
from math import lcm


WAIT, DARK, BRIGHT, OPEN = range(4)
THRESHOLD = Q(3, 7)


def trials():
    """All affine gates. The two observable delays and the heavy delay."""
    for a, b in product(range(10, 18), range(20, 28)):
        yield a, b, 2*b-a


def accuracy(which):
    """Best prediction of one arrival time for each observed pair or singleton."""
    outcomes = defaultdict(Counter)
    for case in trials():
        outcomes[tuple(case[i] for i in which)][case[2]] += 1
    return Q(sum(max(row.values()) for row in outcomes.values()),
             sum(row.total() for row in outcomes.values()))


@dataclass(frozen=True)
class Coast:
    n: int
    hit: Q           # probability of seeing bright given open
    false: Q         # probability of seeing bright given wait
    short: Q         # open unconditionally
    absent: Q = Q()  # unable to open

    def __post_init__(self):
        if self.n < 2 or not 0 <= self.false < self.hit < 1:
            raise ValueError("need n >= 2 and 0 <= false < hit < 1")
        if self.short <= 0 or self.absent < 0 or self.cautious <= 0:
            raise ValueError("need both short and cautious, and nonnegative absence")

    @property
    def cautious(self):
        return 1 - self.short - self.absent

    def evidence(self, u):
        """Posterior opening chances, dark then bright, for prior u > 0."""
        lit = self.hit*u + self.false*(1-u)
        return (1-self.hit)*u/(1-lit), self.hit*u/lit

    def rates(self, profile, force_first=False):
        """Open probabilities under the given rules. Optionally set action 1 to open."""
        if len(profile) != self.n or profile[0] not in (WAIT, OPEN):
            raise ValueError("bad profile size or first decision")
        u = [Q(1) if force_first else self.short+self.cautious*(profile[0] == OPEN)]
        for rule in profile[1:]:
            lit = self.hit*u[-1]+self.false*(1-u[-1])
            take = (1-lit)*(rule & 1)+lit*(rule >> 1)
            u.append(self.short+self.cautious*take)
        return tuple(u)

    def with_relay(self, first):
        """Closed-form last-site rate with a specified first-site opening probability.

        Every subsequent cautious decision follows the light, whether or
        not this is optimal. Useful also when asking about a different rule.
        """
        b = self.cautious*(self.hit-self.false)
        limit = (self.short+self.cautious*self.false)/(1-b)
        return limit+(first-limit)*b**(self.n-1)

    def prediction(self, observational=False):
        """Least fixed profile under the hypotheses of T88.

        For the observational version the first site extrapolates from
        the last site's unconditional opening rate. This is NOT a best
        response to the other rules. Resolve indifference by waiting.
        """
        if self.evidence(1-self.absent)[0] < THRESHOLD:
            raise ValueError("dark at the largest prior must support opening")
        if self.evidence(self.short)[1] <= THRESHOLD:
            return (WAIT,)*self.n
        initial = self.short if observational else Q(1)
        if self.with_relay(initial) <= THRESHOLD:
            return (WAIT,)+(BRIGHT,)*(self.n-1)
        if self.evidence(1-self.absent)[0] == THRESHOLD:
            raise ValueError("strict preference needed for the full cascade")
        return (OPEN,)*self.n

    def update(self, profile, observational=False):
        """Simultaneous revisions given old rules, taking the lower action at ties."""
        u = self.rates(profile)
        at_start = u[-1] if observational else self.rates(profile, True)[-1]
        out = [OPEN if at_start > THRESHOLD else WAIT]
        for prior in u[:-1]:
            dark, bright = self.evidence(prior)
            out.append((dark > THRESHOLD)+2*(bright > THRESHOLD))
        return tuple(out)

    def least(self, observational=False):
        profile = (WAIT,)*self.n
        for step in range(2*self.n):
            newer = self.update(profile, observational)
            if newer == profile:
                return profile, step
            if any(x == DARK or x < y for x, y in zip(newer, profile, strict=True)):
                raise ArithmeticError("order failure")
            profile = newer
        raise ArithmeticError("not stationary after 2n-1 changes")


def payoffs(coast, profile):
    """Small independent audit. Enumerate signals and local types, all integer counts.

    Each component is four times the ex ante expected incremental payoff
    to that site's cautious type times a common integer denominator
    (including its chance of occurring). The other types cannot choose.
    No posterior or threshold test enters these payoffs.
    """
    d = lcm(coast.hit.denominator, coast.false.denominator,
            coast.short.denominator, coast.absent.denominator)
    forced, unable = int(d*coast.short), int(d*coast.absent)
    responsive = d-forced-unable
    on = int(d*coast.false), int(d*coast.hit)
    totals = [0]*coast.n

    def branch(i, first_wants, previous, mass):
        if i == coast.n:
            if first_wants:
                totals[0] += mass*(4 if previous else -3)
            return
        # Even when two choices agree, count all messages. Any
        # suffix of signals and types has total weight d**(2*length).
        for bright, w in enumerate((d-on[previous], on[previous])):
            if not w:
                continue
            weight = w*mass
            if forced:
                branch(i+1, first_wants, 1, weight*forced)
            if unable:
                branch(i+1, first_wants, 0, weight*unable)
            chooses = (profile[i] >> bright) & 1
            weight *= responsive
            if chooses:
                totals[i] += weight*(4 if previous else -3)*d**(2*(coast.n-1-i))
            branch(i+1, first_wants, chooses, weight)

    branch(1, False, 1, forced)
    if unable:
        branch(1, False, 0, unable)
    use = int(profile[0] == OPEN)
    branch(1, use, use, responsive)
    return tuple(Q(x, 4*d**(2*coast.n-1)) for x in totals)


def equilibria(coast):
    """All pure profiles without a profitable unilateral change, for small n."""
    if coast.n > 5:
        raise ValueError("intended for n <= 5")
    profiles = product((WAIT, OPEN), *([range(4)]*(coast.n-1)))
    values = {p: payoffs(coast, p) for p in profiles}
    for p, v in values.items():
        if all(v[i] >= values[p[:i]+(x,)+p[i+1:]][i]
               for i in range(coast.n) for x in ((WAIT, OPEN) if i == 0 else range(4))):
            yield p
