"""I2. Verify two exact collisions by an interval contraction.

No root solver, numerical derivatives or machine floats enter the certificate.
The decimal trial centers merely locate the proposed solutions. The exact
witnesses are the *roots* in the certified boxes, not those rational centers.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

from .common import table
from .provision_proof import Box, SCALE, ceil, cover, num

OUT = Path("results/zero_visits")
CASES = {
    # unknowns x only (b=1), or x and b. ell and q are fixed.
    4: (".4", ".1", (".48516131130430282118436937201661890755150135905282298665652",)),
    5: ("1", ".5", (".99864761280092155991010407843676472048198488021384157363828",
                     "4.63158911778402865696373299352098013113543265157949010484233")),
}
RADIUS = num("1e-43")
HALF = num(".5")


def decay(z):
    """exp(-z). Scale the argument for the alternating exponential bound."""
    u = 1 - cover(z / 8)  # 0 <= z <= 16
    for _ in range(3):
        u = u * u
    return u


def small_log(y):
    """Log(y) via 2 atanh(t), t=(y-1)/(y+1), 0 <= t <= 1/2."""
    t = (y-1)/(y+1)
    if t.lo < 0 or 2*t.hi > SCALE:
        raise ArithmeticError("log series domain")
    term, total = t, num(0)
    for j in range(125):
        total += term / (2*j+1)
        term *= t*t
    # The unscaled remainder is between zero and the first omitted
    # term times the geometric sum, at most 4/3.
    return 2 * Box(total.lo, (total + term*2/251).hi)


LOG2 = small_log(num(2))


def log_box(y):
    if y.lo <= 0:
        raise ArithmeticError("nonpositive log argument")
    d = 0
    while y.lo < SCALE:
        y = y*2
        d += 1
    return small_log(y) - LOG2*d


@dataclass(frozen=True)
class Jet:
    """Enclose the value and its first derivatives on a box."""
    v: Box
    grad: tuple[Box, ...]

    def other(self, a):
        if isinstance(a, Jet):
            if len(self.grad) != len(a.grad):
                raise ValueError("number of variables")
            return a
        return Jet(num(a), (num(0),)*len(self.grad))

    def __add__(self, other):
        b = self.other(other)
        return Jet(self.v + b.v, tuple(x+y for x, y in zip(self.grad, b.grad)))

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, tuple(-u for u in self.grad))

    def __sub__(self, other):
        return self + (-self.other(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        b = self.other(other)
        return Jet(self.v*b.v, tuple(x*b.v + y*self.v for x, y in zip(self.grad, b.grad)))

    __rmul__ = __mul__

    def exp_neg(self):
        p = decay(self.v)
        return Jet(p, tuple(-x*p for x in self.grad))

    def log(self):
        return Jet(log_box(self.v), tuple(x/self.v for x in self.grad))


def active(z):
    return tuple(Jet(y, tuple(num(int(i == j)) for j in range(len(z))))
                 for i, y in enumerate(z))


def calculate(ell, q, z, m):
    """Return the equations D0 D_j - D1 D_(j-1) and extrapolated rival."""
    variables = active(z)
    x = variables[0]
    b = variables[1] if len(z) == 2 else x.other(1)
    logs = [x.other(0)]
    power = num(1)
    for k in range(1, m + 1):
        power *= 1-q
        v = (b*(1-power) + ell*q*k).exp_neg()
        logs.append((1 + x*(v-1)).log())
    D = [u-2*v+w for u, v, w in zip(logs, logs[1:], logs[2:])]
    residuals = [D[0]*D[j] - D[1]*D[j-1] for j in range(2, len(D))]
    t2 = D[1].v/D[0].v
    q2 = 1-t2
    b2 = D[0].v/(q2*q2)
    ell2 = (-logs[1].v - D[0].v/q2)/q2
    return residuals, (ell2, b2, q2)


def mid(x):
    return Fraction(x.lo+x.hi, 2*SCALE)


def precondition(jac):
    """A fixed numerical matrix, computed with exact rational midpoints."""
    if len(jac) == 1:
        return [[num(1/mid(jac[0][0]))]]
    (a, b), (c, d) = (tuple(map(mid, r)) for r in jac)
    det = a*d - b*c
    return [[num(d/det), num(-b/det)], [num(-c/det), num(a/det)]]


def certify(m):
    ell0, q0, point = CASES[m]
    ell, q = num(ell0), num(q0)
    center = tuple(map(num, point))
    n = len(center)
    if n != m-3 or any(u.lo != u.hi for u in center):
        raise ArithmeticError("box center")
    domain = tuple(Box(v.lo - RADIUS.lo, v.hi + RADIUS.lo) for v in center)
    f0, _ = calculate(ell, q, center, m)
    f, (ell2, b2, q2) = calculate(ell, q, domain, m)
    pre = precondition([row.grad for row in f0])
    bounds = {}
    for i, r in enumerate(pre):
        err = sum(y*e.v for y, e in zip(r, f0)).abs_upper()
        norm = sum((int(i == j) - sum(y*e.grad[j] for y, e in zip(r, f))).abs_upper()
                   for j in range(n))
        if (err + norm*RADIUS).hi >= RADIUS.lo:
            raise ArithmeticError("map failed contraction into box")
        bounds[f"correction_over_radius_{i}"] = err/RADIUS
        bounds[f"derivative_row_bound_{i}"] = norm

    x = domain[0]
    b = domain[1] if n > 1 else num(1)
    if x.hi >= SCALE or max(q.hi, q2.hi) >= SCALE:
        raise ArithmeticError("probability >= 1")
    if min(z.lo for z in (ell, ell2, b, b2, q, q2, x)) <= 0:
        raise ArithmeticError("nonpositive parameter")
    # At both representations verify regularity of the four-visit map.
    other = (num(1), *domain[1:])
    f_base, _ = calculate(ell, q, other, 4)
    for suffix, slope in (("base", f_base[0].grad[0]), ("rival", f[0].grad[0])):
        if slope.lo <= 0 <= slope.hi:
            raise ArithmeticError("four-visit local invertibility inconclusive")
        bounds["slope_" + suffix] = slope
    return bounds, {
        "base": (x*HALF, ell, b, q),
        "rival": (HALF, ell2, b2, q2)
    }


def void(params, k):
    psi, ell, b, q = params
    t = num(1)
    for _ in range(k):
        t *= 1-q
    return 1-psi + psi*decay(ell*q*k + b*(1-t))


def rows():
    for m in CASES:
        bounds, rivals = certify(m)
        for name, params in rivals.items():
            psi, ell, b, q = params
            bounds.update({
                name+"_psi": psi, name+"_ell": ell, name+"_b": b, name+"_q": q,
                name+"_mu": ell+b, name+"_c": b/(ell+b),
            })
        for k in range(1, m+2):
            diff = void(rivals["rival"], k) - void(rivals["base"], k)
            zero_possible = diff.lo <= 0 <= diff.hi
            if zero_possible != (k <= m):
                raise ArithmeticError("void difference check")
            bounds[f"void_difference_{k}"] = diff
        for variable, v in bounds.items():
            factor = 10**36
            yield dict(visits=m, variable=variable, low=v.lo*factor//SCALE,
                       high=ceil(v.hi*factor, SCALE), denominator=factor)


if __name__ == "__main__":
    table(OUT/"witnesses.csv", rows())
