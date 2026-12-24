"""Prior prescriptions, weather shared across sites, and inherited chances to decide."""
from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction
from math import exp, expm1, fsum, log, log1p, log2

import numpy as np

from phase2.models.questions import capacity

B, M, W = 24, 1024, 12
GAMMA = log2(W) / log2(M)
LAMBDA = 1. - GAMMA


def cover(m: int, w: int) -> int:
    """Successful answers among m approved ones on a known date, in units of 1/M."""
    if not 1 <= m <= M:
        raise ValueError("Choose between 1 and M admissible actions")
    return min(m, capacity(M, w, 10))


def cost_gap(w: int) -> float:
    return log2(w) - GAMMA * log2(cover(M, w))


def budget(m: int) -> tuple[int, tuple[int, ...], Fraction, int]:
    """Best solo coverage, an allocation, pooled upper value and best solo packet price."""
    cov = [0] + [cover(m, w) for w in range(1, B+1)]
    best = [(0, ())]
    for available in range(1, B+1):
        best.append(max((cov[w] + best[available-w][0], (w,) + best[available-w][1])
                        for w in range(1, min(W, available)+1)))
    # Larger packets cannot improve on W, even in a common budget.
    pooled, w = max((Fraction(B*cov[w], w), w) for w in range(1, W+1))
    return *best[B], pooled, w


@dataclass(frozen=True)
class Sky:
    growth: float  # bits per generation
    log_late: float  # ln(probability of booking late)


def sky(p: float, count: int | None) -> Sky:
    """Optimal window allocation for J>=1 common skies, or private weather if None.

    Work with log(z), z=late/early, to keep a rare all-late event in the
    first-order condition even when its probability underflows. Other terms
    aren't singular. For p=1/2 the independent case can book either date.
    """
    if not .5 <= p <= 1 or (count is not None and count < 1):
        raise ValueError("Need 1/2 <= p <= 1 and a positive number of skies")
    if count is None or p == 1:
        return Sky(log2(2*p), -float('inf'))
    if p == .5:
        return Sky(0., -log(2.))
    n = count
    log_zero = n*log1p(-p)
    mass = np.zeros(n+1)
    pivot = int((n+1)*p)
    mass[pivot] = 1.
    for k in range(pivot, 0, -1):
        mass[k-1] = mass[k] * (k*(1.-p)/((n-k+1)*p))
    for k in range(pivot, n):
        mass[k+1] = mass[k] * ((n-k)*p/((k+1)*(1.-p)))
    mass /= fsum(mass)
    k = np.arange(1, n+1, dtype=float)
    lo, hi = log_zero-log(2.), 0.  # negative and positive directional derivatives
    for _ in range(64):
        x = (lo+hi)/2.
        test = np.sum(mass[1:]*((2.*k-n)/(k+exp(x)*(n-k)))) - exp(log_zero-x)
        if test < 0.:
            lo = x
        else:
            hi = x
    x = (lo+hi)/2.
    b = -expm1(x)/(1.+exp(x))
    log_late = x-log1p(exp(x))
    value = mass[0]*(log(2.)+log_late) + fsum(mass[1:]*np.log1p(b*((2.*k-n)/n)))
    return Sky(value/log(2.), log_late)


@dataclass(frozen=True)
class Bounds:
    growth: Decimal
    net: Decimal
    period: int
    lower: Decimal
    upper: Decimal


def chance(p: str, shared: bool, period: int | None = None) -> Bounds:
    """Eq. 80 using natural logs. Defaults to first strictly supercritical period."""
    with localcontext() as ctx:
        ctx.prec = 60
        a = Decimal(p)
        if not Decimal('.5') < a < 1:
            raise ValueError("Strict probability between .5 and 1 required")
        log_rate = (2*a).ln()
        r = 2*a
        if shared:
            log_rate = a*log_rate + (1-a)*(2-2*a).ln()
            r = 2*(a*a + (1-a)**2)
        cost = (Decimal(M)/W).ln()
        n = int(cost/log_rate)+1 if period is None else period
        if n < 2:
            raise ValueError("Need a period >= 2")
        net = log_rate - cost/n
        if net <= 0:
            raise ValueError("Requires strictly positive long-run growth")
        # Powers in G can underflow; a lost tail changes none of the reported digits.
        geom = (1-r**(-n))/(1-1/r)
        return Bounds(log_rate, net, n, 2*net/(a*r), min(Decimal(1), 4*net/(r*(1-1/geom))))


def inverse_success(u_next: float, h: float, fixed: bool) -> float:
    """Given the future, probability from one site now, eq. 77."""
    if fixed:
        return -expm1(B*log1p(-h*u_next/M))
    q = h*u_next
    return q*(2.-q)


def private_chances(p: float, n: int) -> tuple[float, ...]:
    """Periodic fixed point, private weather. Phase 0 prescribes the unique action."""
    if n < 1 or not .5 <= p <= 1:
        raise ValueError("Bad period or forecast")
    if n*log(2.*p) <= log(M/W):
        return (0.,)*n

    def back(u: float) -> float:
        for _ in range(1, n):
            u = inverse_success(u, p, False)
        return inverse_success(u, p, True)

    lo, hi = 0., 1.
    for _ in range(80):
        mid = (lo+hi)/2.
        if back(mid) > mid:
            lo = mid
        else:
            hi = mid
    rev = [(lo+hi)/2.]
    for _ in range(1, n):
        rev.append(inverse_success(rev[-1], p, False))
    return (rev[0], *rev[:0:-1])


def finite_weather(p: float, n: int, horizon: int, phase: int = 0,
                   samples: int = 1, seed: int | None = None) -> np.ndarray:
    """Average over all offspring conditional on a sampled common calendar for each run."""
    if n < 1 or horizon < 0 or samples < 1 or not .5 <= p <= 1:
        raise ValueError("Bad period, horizon, sample size or probability")
    rng = np.random.Generator(np.random.PCG64(seed))
    u = np.ones(samples)
    for t in reversed(range(horizon)):
        h = np.where(rng.random(samples) < p, p, 1.-p)
        if (t+phase) % n == 0:
            u = -np.expm1(B*np.log1p(-h*u/M))
        else:
            u = h*u*(2.-h*u)
    return u


@dataclass(frozen=True)
class Finite:
    max_factor: Fraction
    normalized_variance: Fraction
    no_cap_extinction_upper: Fraction
    cap_hit_upper: Fraction
    shared_tenth_power: Fraction


def finite_comparison() -> Finite:
    """Finite horizon, one million founders, ten million cap. Eq. 81-86, rational checks."""
    p, n, cap, period, cycles = Fraction(51, 100), 10**6, 10**7, 225, 10
    a, first = 2*p, B*p/M
    repeat = first*a**(period-1)
    peak = repeat**cycles
    variance = (1-p/M+(1-p)*sum(a**(-j) for j in range(1, period)))/first
    variance *= sum(repeat**(-j) for j in range(cycles))
    if not (1 < peak < Fraction(11, 10) and variance < 21000):
        raise AssertionError("Peak population or variance outside the claimed bound")
    # The independent failure bound uses e > 2 and n/(1+variance) > 47.
    failure = Fraction(1, 2**47)
    hit = variance/n/(Fraction(cap, n)/peak-1)**2
    # Tenth power of the fractional (9/10) moment bound. Exact integers, no logs.
    shared = n**9 * (2**9*(p**10+(1-p)**10))**(period*cycles) * Fraction(W, M)**(9*cycles)
    if not (shared < Fraction(6, 10**11)**10 and failure+hit < Fraction(4, 10**4)):
        raise AssertionError("Finite comparison failed")
    return Finite(peak, variance, failure, hit, shared)
