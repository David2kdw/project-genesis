"""The common-photo cosmologies in notes 49–52. Units R=c=1.

Only the event geometry is modelled, not the existence of material for residents.
The scalar reduction uses the most distant pair of cube corners. No enumeration
of 8**n sites or subtraction of huge cosmic times is necessary.
"""
from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal as Dec, localcontext
from functools import lru_cache
from math import ceil, exp, expm1, fsum, inf, isfinite, log, log1p, sqrt

from scipy.integrate import quad
from scipy.optimize import brentq

L = log(2.)
EDGE = 2 / sqrt(3.)
TASKS = ("collect", "old_addresses", "descendants")


def _power_integral(k, log_ratio):
    """Integral of u**(k-1) from 1 to exp(log_ratio)."""
    if k == 0:
        return log_ratio
    if log_ratio == inf and k > 0:
        return inf
    return expm1(k * log_ratio) / k


@lru_cache(maxsize=4096)
def _early_tail(k, n):
    """Comoving light from the last term of (291), divided by B(n)."""
    if n > 2200:
        return 0.  # below binary64 precision even as a separate length
    c = L / 2
    if k == 0:
        factor = 2/c
    elif k == 1:
        factor = 2/c*(1+1/(c*(n+16)))
    else:
        factor = quad(lambda v: 2*exp(-c*v)*(1+v/(n+16))**k, 0, inf,
                      epsabs=2e-13, epsrel=2e-13)[0]
    return exp(-c*n)*factor


@dataclass(frozen=True)
class Sky:
    k: float = 0.
    beta: float = 1.
    alpha: float = 1.

    def __post_init__(self):
        if not (-1 <= self.k <= 1 and 0 <= self.beta <= 1 and 0 <= self.alpha <= 2):
            raise ValueError("outside the family of (288)-(289)")
        if self.k != 0 and self.alpha != 1:
            raise ValueError("vary the calendar exponent at k=0 only")

    def B(self, s):
        return ((s+16)/16)**self.k

    def radius(self, s):
        return self.B(s)*(-expm1(-L*s))

    def integrand(self, s):
        """dp/ds in R units. Also valid beyond the last stored photograph."""
        z = s+16
        return self.B(s)*((1+self.beta/z)*z**(-self.alpha)+2*exp(-L*s/2))

    def motion(self, n):
        """Largest required peculiar speed/c and the fraction still to spare.

        Return them separately. For late times the difference from 1 would
        otherwise disappear in rounding even though it controls feasibility.
        """
        z, k, a = n+16, self.k, self.alpha
        y = log1p(1/z)
        first = z**(1-a)*_power_integral(k+1-a, y)
        # |delta B|/B = |k| times first, since either k=0 or alpha=1
        d = abs(k)*first
        extra = self.beta*z**(-a)*_power_integral(k-a, y)
        extra += quad(lambda v: 2*(1+v/z)**k*exp(-L*v/2), 0, 1)[0] * 2.**(-n/2)
        t = 2.**(-n)
        step = exp(k*y)*t/2
        return ((d*(1-t)+step)/(first+extra),
                ((1-abs(k))*first+extra+d*t-step)/(first+extra))

    def epsilon(self, s):
        """-Hdot/H**2 in (293), robust to very large 2**s."""
        z = s+16
        A = L-self.k/z
        f = (1+self.beta/z)*z**(-self.alpha)
        r = 2*exp(-L*s/2)
        gradient = L-self.alpha/z-self.beta/(z*(z+self.beta))
        return ((f*gradient+r*L/2)/(f+r)-self.k/(z*z*A))/A

    def log_age(self, s):
        """ln(t(s) c/R), factoring out 2**s before integrating (289)."""
        if s <= 0 or not isfinite(s):
            raise ValueError("finite, positive dates only")
        z = s+16
        # Split off u=s-v. The omitted range beyond u=130 has relative
        # size bounded using (1+u/16)**2 * 2**(-u).
        leading = quad(lambda u: exp(-L*u)*(1-u/z)**(-self.alpha)
                       *(1+self.beta/(z-u)), 0, min(s, 130.),
                       epsabs=1e-13, epsrel=1e-13)[0]*z**(-self.alpha)
        extra = 4/L*(-expm1(-L*s/2))*exp(-L*s/2)
        return s*L+log(leading+extra)

    def slack(self, n, y, task):
        """Light left over at log((m+16)/(n+16))=y in units B(n).

        y=inf is allowed. A finite common future exists iff this terminal
        slack is strictly positive. Combine equal powers before evaluating
        so that cancellations at k=1,-1,-1/2 never erase the smaller terms.
        """
        if not 1 <= n <= 1024 or not y >= 0 or task not in TASKS:
            raise ValueError("use n in 1..1024, a nonnegative wait and a known task")
        z, k = n+16, self.k
        h = 2 if task == "old_addresses" else 1
        moving = task == "descendants"
        m = z*expm1(y)+n if y < 12 else inf
        # If y>=12, m>2.7e6 and the exponential remnants at m vanish.
        end = 0.
        if m <= 2200:
            end = exp(k*y)*((exp(-L*m) if moving else 0.)-_early_tail(k, m))
        correction = (self.beta*z**(-self.alpha)*_power_integral(k-self.alpha, y)
                      if self.beta else 0.)
        if self.alpha == 1 and abs(k) > .125:
            # Include the -1*B(m)/B(n) for descendants only.
            slope = 1/k-int(moving)
            term = 0. if slope == 0 else (inf if k*y > 709 else slope*exp(k*y))
            main = fsum((term, -1/k-h))
        else:
            main = z**(1-self.alpha)*_power_integral(k+1-self.alpha, y)-h
            if moving and k*y <= 709 and k != 0:
                main -= exp(k*y)
            elif moving and k == 0:
                main -= 1.
        return fsum((main, correction, h*exp(-L*n), _early_tail(k, n), end))

    def reached(self, n, m, task):
        """Date test using integer ratios, with a guard against a one-step error."""
        if not (isinstance(m, int) and isinstance(n, int) and n <= m):
            raise ValueError("need integer generations n <= m")
        y = log1p((m-n)/(n+16))
        estimate = self.slack(n, y, task)
        if abs(estimate) > 1.e-9:
            return estimate > 0
        # Evaluate power/log terms at the exact integer arguments. The small
        # exponential correction comes from an independently scaled quadrature.
        with localcontext() as ctx:
            ctx.prec = 200
            z, w = Dec(n+16), Dec(m+16)
            ratio = w/z
            k, alpha = Dec(self.k), Dec(self.alpha)

            def integral(e):
                return (ratio**e-1)/e if e else ratio.ln()

            def rem(i):
                return Dec(2)**(-i) if i <= 2200 else 0

            main = z**(1-alpha)*integral(k+1-alpha)
            main += Dec(self.beta)*z**(-alpha)*integral(k-alpha)
            main -= (2 if task == "old_addresses" else 1)*(1-rem(n))
            if task == "descendants":
                main -= ratio**k*(1-rem(m))
            past, future = Dec(_early_tail(self.k, n)), ratio**k*Dec(_early_tail(self.k, m))
            left = main+past-future
            if abs(left) < Dec("1e-12")*(past+future)+Dec("1e-180"):
                raise ArithmeticError("integer test unresolved")
            return left > 0

    def first(self, n, task):
        """Continuous log ratio and first integer generation if well resolved.

        (inf,None) means impossible. Dates above 10**11 retain just the log
        ratio; huge roots beyond binary64 are outside the experiment design.
        """
        lim = self.slack(n, inf, task)
        if lim <= 0:
            return inf, None
        upper = 1.
        while self.slack(n, upper, task) < 0:
            upper *= 2
            if upper > 32768:
                raise ArithmeticError("root outside supported log range")
        y = brentq(lambda y: self.slack(n, y, task), 0., upper, xtol=2e-14)
        if y > log(1e11/(n+16)):
            return y, None
        m = ceil(n+(n+16)*expm1(y))
        for _ in range(4):
            if not self.reached(n, m, task):
                m += 1
            elif self.reached(n, m-1, task):
                m -= 1
            else:
                return y, m
        raise ArithmeticError("integer bracket failed")
