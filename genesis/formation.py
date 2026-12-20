"""F3. Noise along exactly symmetric binary trajectories prior to capacity cuts."""
from __future__ import annotations

import numpy as np

from .conventions import Binary, Convention, fluid, moments


def reflect(census):
    return np.asarray(census)[::-1, ::-1, [1, 0, 2]]


def noise(rule: Convention, balanced):
    """One-step innovation covariance of sqrt(K)*(w,r,wrk,k).

    Returns the site and permutation parts separately. No treatment of
    capacity boundary contacts. See docs/theory/formation.md.
    """
    op = Binary.given(rule)
    y = moments(balanced)
    n, t, d, f = y[:4]
    if abs(y[4:]).max() > 1.e-10 or op.a*n+op.b*t >= 1:
        raise ValueError("need a balanced uncapped step")
    home, spare = rule.shares()
    double = rule.delivered()[..., 2]
    h = op.h*n+op.j*t
    m, l = op.pool
    s = m*n+l*t
    a = op.nu**2*(m*d+l*f)
    signal = np.array([a, s])
    noise_site = np.zeros((4, 4))
    u = rule.mutation
    signs = np.array([[1., 1.], [1., -1.], [-1., 1.], [-1., -1.]])
    for w, r in np.ndindex(2, 2):
        weight = np.outer(u[w], u[r]).ravel()
        local = np.ones((4, 4))
        local[:, :2] = signs
        local[:, 2] = np.prod(signs, axis=1)
        local[:, 2:] = (1-2*w)*(local[:, 2:]-signal/(1-h))
        free = local.copy()
        free[:, 2:] = 0.
        x, z = weight @ local, weight @ free
        xx = (local.T*weight) @ local
        zz = (free.T*weight) @ free
        coupled = rule.local*(np.outer(x, z)+np.outer(z, x))
        coupled += 2*(1-rule.local)*np.outer(z, z)
        for k in range(3):
            mean = home[r, k]*x+spare[r, k]*z
            raw = home[r, k]*xx+spare[r, k]*zz+double[r, k]*coupled
            noise_site += balanced[w, r, k]*(raw-np.outer(mean, mean))
    noise_perm = np.zeros((4, 4))
    noise_perm[2:, 2:] = ((n-h)/(1-h))*(np.array([[s, a], [a, s]])
                                          - np.outer(signal, signal)/(1-h))
    return noise_site, noise_perm


def projected(rule, horizon):
    """At each t, decompose variance into initial, site and matching components."""
    op = Binary.given(rule)
    census = rule.founders()
    gain = np.array([1., 1., 0., 0.])
    cov = np.zeros((3, 4, 4))
    cov[0] = np.diag([1., 1., 0., 0.])
    for t in range(horizon+1):
        axis = gain/(gain @ gain)
        variance = axis @ cov @ axis
        yield t, moments(census), gain.copy(), cov.copy(), variance
        if t == horizon:
            break
        mat = op.odd(moments(census))
        site, pairing = noise(rule, census)
        gain = mat @ gain
        cov = mat @ cov @ mat.T
        cov[1] += site
        cov[2] += pairing
        census = fluid(rule, census).census
        census = .5*(census+reflect(census))


def binary_steps(op: Binary, bias, horizon):
    """Vectorized deterministic trajectories. Initial signs independent at given bias."""
    e = np.atleast_1d(bias)
    if e.ndim != 1 or np.any(np.abs(e) > 1):
        raise ValueError("one-dimensional vector of initial means required")
    y = np.zeros((8, len(e)))
    y[0] = 1.
    y[2] = e*e
    y[4] = y[5] = e
    h, j, v = op.h, op.j, op.nu
    m, l = op.pool
    for _ in range(horizon):
        n, t, d, f, w, r, u, k = y
        z = h*n+j*t
        s = m*n+l*t
        cap = z+s >= 1.
        c = np.minimum(1., (1-z)/np.maximum(s, 1.e-250))
        a, b = h+c*m, j+c*l
        sig = c*((1-h)*w-j*u)/(1-z)
        y = np.array([np.minimum(1., z+s), v*(h*d+j*f+sig*(m*r+l*k)),
                      v*v*(a*d+b*f), v*(z+sig*(m*w+l*u)),
                      v*(a*w+b*u), v*(a*r+b*k),
                      v*v*(h*r+j*k+sig*(m*d+l*f)), h*w+j*u+sig*s])
        yield cap, y


def entry_by(op, bias, horizon=1200, agreement=.9):
    """Binary full capacity with a concordant triple fraction at least agreement.

    The eight moments are insufficient to resolve blank marks in general.
    Count the current signs at equality with the *prior writer*, deriving
    the mass with a valid mark among those signs from the assignment rule.
    """
    e = np.atleast_1d(bias)
    prior = np.zeros((8, len(e)))
    prior[0] = 1.
    prior[2] = e*e
    prior[4] = prior[5] = e
    passed = np.zeros(len(e), dtype=bool)
    h, j, v = op.h, op.j, op.nu
    m, l = op.pool
    for cap, y in binary_steps(op, e, horizon):
        if np.any(cap & ~passed):
            n, t, d, f, w, r, u, k = prior
            H, S = h*n+j*t, m*n+l*t
            # All blanks receive a pooled copy if full. Its sign law is
            # independent of the destination in the deterministic mapping.
            pw, pr = v*(m*w+l*u), v*(m*r+l*k)
            pd = v*v*(m*d+l*f)
            mass = (1-n)/np.maximum(S, 1.e-250)
            diagonal = y[:4].sum(axis=0) - mass*(S+pd)
            orientation = y[4:].sum(axis=0) - mass*(pw+pr)
            passed |= cap & (diagonal+abs(orientation) >= 8*agreement)
        prior = y
    return passed
