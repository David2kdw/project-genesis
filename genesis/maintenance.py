"""Binary stationary censuses, reconstruction and local linearization (F4).

Root enumeration applies to the specific base probabilities in Convention.
The numerical boundary tolerance is for display and exploration. The exact
classification is in docs/theory/maintenance.md and the rational verifier.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from math import sqrt

import numpy as np
from scipy.optimize import brentq

from .conventions import Binary, Convention, critical_local


def _check(rule):
    if replace(rule, change=.003, local=.6) != Convention() or not 1.e-6 <= rule.change <= .02:
        raise ValueError("steady roots require default F1 probabilities and 1e-6<=change<=.02")


@dataclass(frozen=True, slots=True)
class Root:
    """A trial point (n, t). The full and lower solutions both use t>=t0."""
    op: Binary
    n: float
    t: float
    c: float
    C: float
    E: float
    H: float
    N: float
    U: float
    J: float
    Q: float
    P: float
    xi: float
    z: float

    @classmethod
    def trial(cls, op, n=1., t=None):
        h, j, v = op.h, op.j, op.nu
        m, l = op.pool
        if t is None:
            t = (1-op.a)/op.b
        H, N = h+j*t, m+l*t
        c = (1-H)/N
        B = j+c*l
        C, E = t+(1-v)/(v*B), t+(1-v*v)/(v*v*B)
        U, J = h+j*C, h/E+j
        xi = n*(1-U)/(1-n*H)
        z = U+(1-H)*xi
        Q, P = c*(m+l*C), c*(m/E+l)
        return cls(op, n, t, c, C, E, H, N, U, J, Q, P, xi, z)

    @property
    def Z(self):
        return self.t-self.op.nu**2*self.J*self.H

    @property
    def f(self):
        v = self.op.nu
        return (self.C*self.t+v*self.z*self.H)/(v*self.C*self.J+self.z)

    @property
    def residual(self):
        return self.U*self.z/self.C+self.xi*self.P*self.f-self.C/self.op.nu**2

    def moments(self, sign=1):
        """Normalized formulas returned on the unnormalized scale (per capacity)."""
        if sign not in (-1, 0, 1) or self.n <= 0:
            raise ValueError("positive density and a sign in (-1, 0, 1) required")
        v = self.op.nu
        if sign:
            den = v*self.xi*self.Q*(v*self.J+self.z/self.C)
            if self.Z < -1.e-13 or abs(self.residual) > 1.e-11:
                raise ValueError("trial is not a biased root")
            w = sign*sqrt(max(0., self.Z)/den)
            f = self.f
        else:
            if abs(self.Z) > 1.e-11:
                raise ValueError("trial is not a balanced root")
            w = 0.
            f = v*self.H
        return self.n*np.array([1., self.t, f/self.E, f, w, self.z*w/self.C,
                                self.C*w, self.z*w])


def reconstruct(rule, y):
    """Reconstruct one next census from moments, also off equilibrium."""
    op = Binary.given(rule)
    n, t, d, f, w, r, u, k = y
    a = np.array([[1.], [-1.]])
    b = a.T
    x = (n+a*w+b*r+a*b*d)/4
    weighted = (t+a*u+b*k+a*b*f)/4
    reserve = op.h*x+op.j*weighted
    m, l = op.pool
    proposal = m*x+l*weighted
    space = np.r_[(x-reserve).sum(axis=1), 1.-n]
    c = op.fraction(n, t)
    mut = rule.mutation
    out = np.zeros(rule.size)
    out[:, :, :2] = np.einsum("ij,ip,jq->pqi", reserve, mut, mut)
    if space.sum() > 0:
        out += (mut.T @ proposal @ mut)[:, :, None]*(space*c/space.sum())
    return out


def minimum(rule):
    """Local reservation at the endpoint of the full biased branch."""
    _check(rule)

    def at(local):
        return Root.trial(Binary.given(replace(rule, local=local))).residual
    return brentq(at, 0., .2, xtol=1.e-15)


def crossing_density(rule):
    """Transverse switch at the balanced boundary (sets local to that boundary)."""
    _check(rule)
    op = Binary.given(replace(rule, local=critical_local(rule)))
    return brentq(lambda n: Root.trial(op, n).residual, 0., 1., xtol=1.e-16)


def states(rule, balanced_density=1.):
    """Yield (branch, root, unnormalized moments), showing the positive sign once.

    At the balanced boundary, choose one representative density on (0,1].
    Classify points within 1e-12 of a threshold as on the threshold.
    """
    _check(rule)
    if not 0. < balanced_density <= 1.:
        raise ValueError("representative density must lie in (0,1]")
    lo, hi = minimum(rule), critical_local(rule)
    op = Binary.given(rule)
    t0 = (1-op.a)/op.b
    tol = 1.e-12
    if rule.local < lo-tol:
        return
    if abs(rule.local-lo) <= tol:
        root = Root.trial(op)
        yield "edge", root, root.moments()
        return
    t = brentq(lambda val: Root.trial(op, t=val).residual, t0, 1., xtol=1.e-15)
    root = Root.trial(op, t=t)
    yield "full", root, root.moments()
    if rule.local < hi-tol:
        n = brentq(lambda val: Root.trial(op, n=val).residual, 0., 1., xtol=1.e-16)
        root = Root.trial(op, n=n)
        yield "lower", root, root.moments()
    elif rule.local > hi+tol:
        t = brentq(lambda val: Root.trial(op, t=val).Z, t0, 1., xtol=1.e-15)
        root = Root.trial(op, t=t)
        yield "balanced", root, root.moments(0)
    else:
        root = Root.trial(op, n=balanced_density)
        yield "line", root, root.moments(0)


def jacobian(op, y, capped=None):
    """Differentiate the eight-coordinate update. Pick a side if exactly capped.

    The expression also accepts scalar objects with arithmetic for interval
    enclosures when an explicit side is supplied.
    """
    n, t, d, f, w, r, u, k = y
    m, l = op.pool
    h, j, v = op.h, op.j, op.nu
    V, S = 1-h*n-j*t, m*n+l*t
    if capped is None:
        if abs(V-S) < 1.e-13:
            raise ValueError("at the switch specify a side")
        capped = V < S
    c = V/S if capped else 1
    A, B = h+c*m, j+c*l
    z = ((1-h)*w-j*u)/V
    s = c*z
    out = []
    for i in range(8):
        dn, dt, dd, df, dw, dr, du, dk = (int(i == jx) for jx in range(8))
        p = h*dn+j*dt
        dc = -(A*dn+B*dt)/S if capped else 0
        ds = c*((1-h)*dw-j*du+z*p)/V+z*dc
        out.append([
            0 if capped else A*dn+B*dt,
            v*(h*dd+j*df+s*(m*dr+l*dk)+ds*(m*r+l*k)),
            v*v*(A*dd+B*df+dc*(m*d+l*f)),
            v*(p+s*(m*dw+l*du)+ds*(m*w+l*u)),
            v*(A*dw+B*du+dc*(m*w+l*u)),
            v*(A*dr+B*dk+dc*(m*r+l*k)),
            v*v*(h*dr+j*dk+s*(m*dd+l*df)+ds*(m*d+l*f)),
            dw if capped else h*dw+j*du+s*(m*dn+l*dt)+ds*S,
        ])
    return np.array(out).T
