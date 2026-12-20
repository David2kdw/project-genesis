"""One-use controllers coupled by a separate material mark at each site.

Each renewal consumes a supplied stream increment. The only work outcome with a
gain is a high-to-low transition. The working alphabet has no preferred offset.
The fluid limit and the individual-history engine use the same validation rules.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import log, isfinite

import numpy as np

from .finite import integer


@dataclass(frozen=True, slots=True)
class Convention:
    d: int = 2
    same: float = .95
    setting: float = .65
    reset: float = .8
    success: float = .95
    local: float = .6
    change: float = .003

    def __post_init__(self):
        integer(self.d, "alphabet", 2, 64)
        for key in ("same", "setting", "reset", "success", "local", "change"):
            x = getattr(self, key)
            if isinstance(x, bool) or not isinstance(x, (int, float, np.number)) or not (
                    isfinite(x) and 0 <= x <= 1):
                raise ValueError(f"invalid {key} probability")
        if not 0 < self.setting < 1 or self.setting <= self.base:
            raise ValueError("setting must exceed the reference mass and be below 1")

    @property
    def base(self):
        return 1 / self.d

    @property
    def unit(self):
        """One activation in k_B T."""
        return log((self.d-1)*self.setting / (1-self.setting))

    @property
    def size(self):
        return self.d, self.d, self.d+1

    @property
    def mutation(self):
        noise = self.change/(self.d-1)
        return (1-self.change-noise)*np.eye(self.d)+noise

    @property
    def high(self):
        """Probability Y=0 given current reader and previous offset (last = blank)."""
        d = self.d
        mat = np.full((d, d+1), (1-self.same)/(d-1))
        np.fill_diagonal(mat, self.same)
        mat[:, -1] = self.base
        return mat

    def attempts(self, mode="normal"):
        """Probabilities of zero, one or two attempts. Axis order reader, mark, count."""
        m = self.high
        if mode == "random":
            m.fill(self.base)
        elif mode == "bypass":
            z = np.zeros_like(m)
            return np.stack([z, z+1, z], axis=-1)
        elif mode != "normal":
            raise ValueError("unknown read mode")
        win = self.reset*m*(1-self.setting)
        loss = self.reset*(1-m)*self.setting
        return np.stack([loss, 1-win-loss, win], axis=-1)

    def delivered(self, mode="normal"):
        """Distribution after independent ticket failures."""
        g = self.success
        thinning = np.array([[1., 0., 0.], [1-g, g, 0.],
                             [(1-g)**2, 2*g*(1-g), g*g]])
        return self.attempts(mode) @ thinning

    def shares(self, mode="normal"):
        tickets = self.delivered(mode)
        home = self.local*(tickets[..., 1]+tickets[..., 2])
        return home, tickets[..., 1]+2*tickets[..., 2]-home

    def founders(self, bias=0., density=1.):
        """Fluid iid start. Binary bias is the mean of each sign (offset 0 = +1)."""
        if not -1 <= bias <= 1 or not 0 <= density <= 1 or (self.d != 2 and bias):
            raise ValueError("invalid bias or density")
        u = np.full(self.d, self.base)
        u[0] += bias/2
        u[1] -= bias/2
        out = np.zeros(self.size)
        out[:, :, self.d] = density*np.outer(u, u)
        return out


@dataclass(slots=True)
class Division:
    """Masses have already been divided by capacity. The last mark is blank."""
    reserved: np.ndarray
    pooled: np.ndarray
    viable: float
    served: float

    @property
    def census(self):
        return self.reserved + self.pooled


def fluid(rule: Convention, census, mode="normal") -> Division:
    """One deterministic large-K step from fractions by (writer, reader, mark)."""
    x = np.array(census, dtype=float)
    if x.shape != rule.size or np.min(x) < -1.e-12 or not x.sum() <= 1+1.e-12:
        raise ValueError("census must be a subprobability with the specified shape")
    x = np.maximum(x, 0.)
    h, p = rule.shares(mode)
    u = rule.mutation
    # Before a new setting is chosen, the old writer is exactly the mark offset.
    local = (x*h).sum(axis=2)
    home = np.zeros_like(x)
    home[:, :, :-1] = np.einsum("ij,ia,jb->abi", local, u, u, optimize=True)
    proposals = u.T @ (x*p).sum(axis=2) @ u
    space = np.r_[(x*(1-h)).sum(axis=(1, 2)), max(0., 1-x.sum())]
    total = float(proposals.sum())
    norm = max(total, space.sum())
    pooled = proposals[:, :, None]*(space/norm if norm else space)
    return Division(home, pooled, float(local.sum()+total), min(1., space.sum()/total) if total else 1.)


def dilute(rule: Convention, mode="normal"):
    """Rows of the mean descendant matrix when all pooled destinations are blank."""
    u = rule.mutation
    h, p = rule.shares(mode)
    if rule.d > 8:
        raise ValueError("dense dilute matrix limited to 8 symbols")
    shape = rule.size
    m = np.zeros((int(np.prod(shape)), *shape))
    for i, (w, r, k) in enumerate(np.ndindex(shape)):
        offspring = np.outer(u[w], u[r])
        m[i, :, :, w] = h[r, k]*offspring
        m[i, :, :, -1] = p[r, k]*offspring
    return m.reshape(len(m), -1)


def moments(census):
    """Binary order n, rk, wr, wk (even), w, r, wrk, k (odd). Blank k=0."""
    x = np.asarray(census)
    if x.shape != (2, 2, 3):
        raise ValueError("expected binary controller census")
    w, r, k = np.indices((2, 2, 3))
    w, r, k = 1-2*w, 1-2*r, np.where(k == 2, 0, 1-2*k)
    return np.array([(x*y).sum() for y in (1, r*k, w*r, w*k, w, r, w*r*k, k)])


@dataclass(frozen=True, slots=True)
class Binary:
    """Signed-moment reduction. Independent formulas for the binary case."""
    a: float
    b: float
    h: float
    j: float
    nu: float

    @classmethod
    def given(cls, rule: Convention):
        if rule.d != 2:
            raise ValueError("binary rules required")
        p, x, r, g = rule.same, rule.setting, rule.reset, rule.success
        a = g*(1+r*(.5-x))
        b = g*r*(p-.5)
        h = a-.5*g*g*r*(1-x)
        j = b*(1-g*(1-x))
        return cls(a, b, rule.local*h, rule.local*j, 1-2*rule.change)

    @property
    def pool(self):
        return self.a-self.h, self.b-self.j

    def fraction(self, n, t):
        m, l = self.pool
        spare = m*n+l*t
        if spare <= 0:
            return 1.
        return min(1., max(0., (1-self.h*n-self.j*t)/spare))

    def step(self, y):
        n, t, d, f, w, r, u, k = y
        h, j, v = self.h, self.j, self.nu
        m, l = self.pool
        c = self.fraction(n, t)
        a, b = h+c*m, j+c*l
        total = h*n+j*t
        # Mean signed mark in all unreserved places. Count blanks in denominator.
        signal = ((1-h)*w-j*u)/(1-total) if total < 1 else 0.
        s = c*signal
        return np.array([a*n+b*t, v*(h*d+j*f+s*(m*r+l*k)),
                         v*v*(a*d+b*f), v*(total+s*(m*w+l*u)),
                         v*(a*w+b*u), v*(a*r+b*k),
                         v*v*(h*r+j*k+s*(m*d+l*f)), h*w+j*u+s*(m*n+l*t)])

    def even(self, c=1.):
        """Linear restriction at a fixed fraction of pooled tickets served."""
        h, j, v = self.h, self.j, self.nu
        m, l = self.pool
        a, b = h+c*m, j+c*l
        return np.array([[a, b, 0, 0], [0, 0, v*h, v*j],
                         [0, 0, v*v*a, v*v*b], [v*h, v*j, 0, 0]])

    def odd(self, y):
        """Linearization transverse to a balanced trajectory. y contains even terms."""
        n, t, d, f = y[:4]
        h, j, v = self.h, self.j, self.nu
        m, l = self.pool
        c = self.fraction(n, t)
        a, b = h+c*m, j+c*l
        free = 1-h*n-j*t
        if free <= 0:
            raise ValueError("derivative at fully reserved state is undefined")
        x = c*(m*d+l*f)/free
        z = c*(m*n+l*t)/free
        return np.array([[v*a, 0, v*b, 0], [0, v*a, 0, v*b],
                         [v*v*x*(1-h), v*v*h, -v*v*x*j, v*v*j],
                         [h+z*(1-h), 0, j*(1-z), 0]])

    def balanced(self, c=1.):
        """Perron root and even moments normalized to unit density."""
        if not (0 < self.h and 0 < self.j and 0 < self.nu < 1 and 0 <= c <= 1):
            raise ValueError("require positive reservations, p>.5 and 0<change<.5")
        values, vectors = np.linalg.eig(self.even(c))
        i = values.real.argmax()
        return values[i].real, vectors[:, i].real / vectors[0, i].real


def critical_local(rule):
    """Reservation probability for unit symmetric growth, possibly above 1."""
    from dataclasses import replace
    op = Binary.given(replace(rule, local=1.))
    a, b, h, j, v = op.a, op.b, op.h, op.j, op.nu
    if not (0 < v < 1 and b > 0 and a < 1 and h > 0):
        raise ValueError("require positive informative contacts and 0<change<.5")
    t = (1-a)/b
    ratio = v*v*b/(1-v*v*a)
    return (t/(v*v*(h+j*t)*(h*ratio+j)))**.5
