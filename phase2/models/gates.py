"""Two start dates on one exogenous schedule. See theory/01-lead.md §§1-5.

Times are continuous. Marks are redrawn per opportunity, not fixed per gate.
The simulator draws order statistics analytically. No time step or last date.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import isfinite, sqrt
from typing import Iterable, Iterator

import numpy as np
from scipy.integrate import quad
from scipy.special import erf, gammainc, gammaln

Array = np.ndarray


@dataclass(frozen=True)
class Gate:
    """Poisson rate, independent uniform extra time in [0, spread]."""

    rate: float
    spread: float = 0.0

    def __post_init__(self) -> None:
        if not (0 < self.rate < np.inf and 0 <= self.spread < np.inf):
            raise ValueError("Expected a positive rate and a nonnegative spread, both finite")

    @classmethod
    def corridor(cls, length: float, density: float, inverse_speed_gap: float) -> Gate:
        """A 1D segment with intensity per unit length per unit time. Eq. (12)."""
        if length <= 0 or density <= 0:
            raise ValueError("Positive length and density required")
        return cls(density * length, inverse_speed_gap * length)

    def count(self, wait: Array) -> Array:
        """Mean number H(w) of acceptable events by the extra time w."""
        w = np.maximum(wait, 0.0)
        d = self.spread
        if d == 0:
            return self.rate * w
        m = np.minimum(w, d)
        return self.rate * ((w - m) + m * m / (2 * d))

    def waiting(self, noise: Array) -> Array:
        """Unrestricted late wait, inverse H at unit exponential noise."""
        u = noise / self.rate
        d = self.spread
        if d == 0:
            return u
        return np.where(u < d / 2, np.sqrt(2 * d * u), u + d / 2)

    def strip(self, z: Array, noise: Array) -> Array:
        """Min finish U from readiness dates in [0,z). Invert H(w)-H(w-z).

        For d>0 its derivative is rate/d times the length of [0,z] intersect
        [w-d,w]. Integrate the rising, flat and falling parts of this trapezoid.
        The strip might contain no event. Then U=+inf.
        """
        u = noise / self.rate
        d = self.spread
        if d == 0:
            return np.where(u < z, u, np.inf)
        a = np.minimum(z, d)
        out = np.full_like(u, np.inf, dtype=float)
        lo = (u < z) & (u < a * a / (2 * d))
        hi = (u < z) & (u >= z - a * a / (2 * d))
        mid = (u < z) & ~lo & ~hi
        out[lo] = np.sqrt(2 * d * u[lo])
        out[hi] = z[hi] + d - np.sqrt(2 * d * (z[hi] - u[hi]))
        out[mid] = d * u[mid] / a[mid] + a[mid] / 2
        return out

    @property
    def scale(self) -> float:
        """a, the unique time with H(a)=1."""
        return float(self.waiting(np.asarray(1.0)))

    def step(self, z: Array, rng: np.random.Generator) -> tuple[Array, Array, Array]:
        """Coupled gap Y, early and late waits. z is an array of nonnegative gaps."""
        first = self.strip(z, rng.exponential(size=z.shape))
        late = self.waiting(rng.exponential(size=z.shape))
        early = np.minimum(first, z + late)
        return (z + late) - early, early, late


@dataclass(frozen=True)
class Replay:
    """Only strictly positive differences, with the full denominator."""
    n: int
    trials: int
    R: float
    gaps: Array

    @property
    def surviving(self) -> int:
        return self.gaps.size

    @property
    def survival(self) -> float:
        return self.surviving / self.trials

    @property
    def mean(self) -> float:
        return float(np.sum(self.gaps)) / self.trials

    @property
    def mean_se(self) -> float:
        s2 = float(np.sum(self.gaps**2)) / self.trials
        return sqrt(max(0.0, s2 - self.mean**2) / (self.trials - 1))


def replay(gates: Iterable[Gate], x: float, trials: int, rng: np.random.Generator,
           checkpoints: Iterable[int]) -> Iterator[Replay]:
    """One pair of starts per world. Drop merged pairs, keeping N fixed."""
    if not isfinite(x) or x <= 0 or trials < 2:
        raise ValueError("Need a finite positive lead and at least two worlds")
    points = set(checkpoints)
    if not points or min(points) < 1:
        raise ValueError("Nonempty set of positive checkpoints required")
    z = np.full(trials, x, dtype=float)
    r2 = 0.0
    for i, gate in enumerate(gates, start=1):
        r2 += gate.scale**2
        y, _, _ = gate.step(z, rng)
        z = y[y > 0]
        if i in points:
            yield Replay(i, trials, sqrt(r2), z)
            points.remove(i)
            if not points:
                return
    raise ValueError(f"Not enough gates for {sorted(points)}")


def deadline(n: int, x: float, rate: float = 1.0) -> tuple[float, float]:
    """Optimal deadline and D=V for n fixed-rate, mark-free gates. Eq. (8)."""
    if n < 1 or x <= 0 or rate <= 0:
        raise ValueError("n, x, rate must be positive")
    h = x if n == 1 else x / (-np.expm1(-rate * x / (n - 1)))
    return float(h), float(gammainc(n, rate * h) - gammainc(n, rate * (h - x)))


def gamma_survival(n: int, x: float, rate: float = 1.0) -> float:
    """Eq. (7) via quadrature after centering and scaling a Gamma(n,1).

    Numerical reference for this study (n<=65536 and rates/leads used here).
    Outside ±14 standard deviations, use the analytic gamma tail as a bound.
    """
    if n < 1 or x <= 0 or rate <= 0:
        raise ValueError("n, x, rate must be positive")
    if n == 1:
        return float(-np.expm1(-rate * x))
    std = sqrt(n)
    y0 = max(0., n - 14 * std)
    y1 = n + 14 * std
    # Use a longer right tail at small n. Check total omitted mass explicitly.
    if 1 - gammainc(n, y1) > 1e-14:
        y1 += 60
    if gammainc(n, y0) + (1 - gammainc(n, y1)) > 2e-13:
        raise ArithmeticError("Check gamma integration bounds")
    center = (n - 1) * np.log(float(n)) - n - gammaln(n)

    def integrand(t):
        a = std * t
        logpdf = center + (n - 1) * np.log1p(a / n) - a
        return std * np.exp(logpdf) * erf(x * rate / (2 * sqrt(n + a)))

    return float(quad(integrand, (y0 - n) / std, (y1 - n) / std,
                      epsabs=1e-12, epsrel=1e-12, points=[0.])[0])


def linear_survival(n: int, x: float, rate: float = 1.0) -> float:
    """Rates rate, 2*rate, ..., n*rate. Independent exponential maxima, no marks."""
    if n < 1 or x <= 0 or rate <= 0:
        raise ValueError("n, x, rate must be positive")
    q = np.exp(-x * rate)

    def integrand(v):
        return np.exp(n * np.log1p(q * np.expm1(np.log(v) / n)))

    return float(2 * quad(integrand, 0, 1, epsabs=1e-12, epsrel=1e-12)[0] - 1)


def independent_times(rates: Array, trials: int, rng: np.random.Generator) -> Array:
    """Single-history total waits. Draw one independent column per station."""
    t = np.zeros(trials)
    for rate in rates:
        t += rng.exponential(1.0 / rate, trials)
    return t


def spectral_survival(rates: Array, x: float) -> float:
    """Invert the characteristic function from (6). For the studied scale range.

    k=t/R. At t>cutoff replace any m of the factors by (t*b_i)^(-2)
    to bound the absolute tail by product(b_i^-2)*cutoff^(-2*m)/(pi*m).
    """
    rates = np.asarray(rates, dtype=float)
    if not (rates.ndim == 1 and rates.size and np.isfinite(rates).all()
            and (rates > 0).all() and x > 0):
        raise ValueError("Nonempty vector of finite positive rates and a positive x")
    n = len(rates)
    if n == 1:
        return float(-np.expm1(-rates[0] * x))
    if n == 2:
        a, b = sorted(rates)
        delta = b - a
        term = np.expm1(-delta * x) / delta if delta else -x
        return float(-np.expm1(-a * x) + np.exp(-a * x) * (a*a / (a+b)) * term)
    R = np.linalg.norm(1.0 / rates)
    b = np.sort(1.0 / (R * rates))[::-1]
    m = np.arange(1, min(n, 32) + 1)
    log_bound = -2 * np.log(b[:len(m)]).cumsum() - np.log(np.pi * m)
    end = np.exp(((log_bound - np.log(1.e-14)) / (2*m)).min())
    ratio = x / R

    def integrand(t):
        product = np.exp(-np.log1p((b * t)**2).sum())
        return (2 * ratio / np.pi) * np.sinc(ratio * t / np.pi) * product

    return float(quad(integrand, 0., end, points=[1.0, 4.0, 12.0],
                      epsabs=2.e-12, epsrel=2.e-12, limit=500)[0])
