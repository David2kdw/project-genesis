"""Two-station order prediction during a change of clocks. See theory/28.

Lengths are in units of station separation. z is the time for an invention
to cross this distance. Simultaneous sources form a planar Poisson process.
Results are per *sensitive pair*, independently placed relative to sources.
"""
from __future__ import annotations

from math import acos, cos, pi, sin, sqrt

import numpy as np
from scipy.special import roots_legendre


def _check(z, horizon):
    if not isinstance(z, int) or z < 1:
        raise ValueError("use positive integer crossing time")
    if horizon is not None and (not isinstance(horizon, int) or horizon < 0):
        raise ValueError("use a nonnegative integer horizon or None")


def union_area(x, y):
    """Disks a unit apart, with 0 <= x <= y. Radii clip at zero."""
    x, y = np.broadcast_arrays(np.maximum(0., x), np.maximum(0., y))
    if (x > y).any():
        raise ValueError("smaller disk first")
    area = np.array(pi * y**2)
    separate = x + y <= 1
    area[separate] += pi*x[separate]**2
    lens = ~separate & (y-x < 1) & (x > 0)
    a, b = x[lens], y[lens]
    u = np.arccos(np.clip((1 - (b-a)*(b+a))/(2*a), -1, 1))
    v = np.arccos(np.clip((1 + (b-a)*(b+a))/(2*b), -1, 1))
    area[lens] = (pi-u)*a**2 + (pi-v)*b**2 + a*np.sin(u)
    return area


def _rule(edges, order):
    """Smooth each segment's endpoints to integrate near tangencies."""
    x, w = roots_legendre(order)
    a = np.array(edges[:-1])[:, None]
    widths = np.diff(edges)[:, None]
    angle = (pi/4)*(x+1)
    t = a + widths*np.sin(angle)**2
    wt = widths*(pi/4)*np.sin(2*angle)*w
    return t.ravel(), wt.ravel()


def survival(densities, z=32, horizon=None, order=48, tail=50.):
    """Return rows P(N>=k) for k=1..z, one column per density.

    N counts pairs of sends with different clocks in days 0..horizon-1.
    The daily switch deadline has one common random phase. For each k,
    integrate the probability of first station adopting in a given day
    and the second k days or more later, multiply by two for symmetry.
    For validated ranges and a truncation bound see results/front.
    """
    _check(z, horizon)
    dens = np.asarray(densities, dtype=float)
    if (dens.ndim != 1 or dens.size == 0 or (dens <= 0).any()
            or not np.isfinite(dens).all() or order < 2 or not 0 < tail < 750):
        raise ValueError("provide positive finite planar densities and quadrature controls")
    limit = z*sqrt(tail/(pi*dens.min()))
    grid = z * 2.**np.arange(-max(0, int(np.ceil(np.log2(dens.max())/2)))-3,
                              max(0, int(np.ceil(np.log2(limit/z))))+1)
    result = np.zeros((z, dens.size))
    for k in range(1, min(z, z if horizon is None else horizon)+1):
        end = min(limit, horizon-k+1) if horizon is not None else limit
        # First argument changes sign at 1, circles first touch at
        # 2t = z-k+1 and z-k+2. Internal tangency depends on k only.
        knots = [1., .5*(z-k+1), .5*(z-k+2), *grid]
        edges = sorted({0., end, *(x for x in knots if 0 < x < end)})
        t, w = _rule(edges, order)
        y = (t+(k-1))/z
        # At k=z the smaller disk is contained exactly (no numerical lens).
        small = (pi*y**2 if k == z else union_area((t-1)/z, y))[:, None]
        extra = union_area(t/z, y)[:, None] - small
        # Avoid subtracting two nearly equal void probabilities.
        delta = -np.expm1(-dens*np.maximum(0., extra))
        result[k-1] = 2 * (w @ (np.exp(-dens*small)*delta))
    return result


def straight(z=32):
    """Survivals for one planar front, uniform orientation and phase."""
    _check(z, None)
    tails = []
    for k in range(1, z+1):
        a, b = acos(k/z), acos((k-1)/z)
        # 1 up to angle a, then z cos(theta)-k+1, then 0.
        tails.append(2/pi * (a+z*(sin(b)-sin(a))-(k-1)*(b-a)))
    return np.array(tails)


def average(values, tails):
    """Any finite score as a function of observed window length."""
    v, p = np.asarray(values, float), np.asarray(tails, float)
    if v.ndim != 1 or p.ndim not in [1, 2] or v.size != p.shape[0]+1:
        raise ValueError("score at 0..z, tails at 1..z")
    return v[0]+np.diff(v)@p


def check_by_points(density, z=32, horizon=None, *, n, seed, exponent=18.):
    """Independent Monte Carlo from *points*, no union areas.

    Draw the Poisson process in a rectangle covering both cutoff disks.
    Infinite horizon: record a bound on potentially truncated samples.
    If either disk is empty, the missed boundary can affect that sample.
    Finite horizon: use the full necessary radius unless larger than cutoff.
    """
    _check(z, horizon)
    if n < 1 or not 0 < density < np.inf or exponent <= 0:
        raise ValueError("positive n, finite density and positive cutoff exponent required")
    rng = np.random.default_rng(seed)
    radius = sqrt(exponent/(pi*density))
    exact = horizon is not None and horizon/z <= radius
    if exact:
        radius = horizon/z
    mean = density * (2*radius) * (1+2*radius)
    hist = np.zeros(z+1, dtype=np.int64)
    clipped = 0
    size = min(8192, max(1, int(500000/max(1., mean))))
    for start in range(0, n, size):
        m = min(size, n-start)
        which = np.repeat(np.arange(m), rng.poisson(mean, m))
        x = rng.uniform(-radius, 1+radius, len(which))
        y = rng.uniform(-radius, radius, len(which))
        dist = np.full((2, m), radius)
        for j in (0, 1):
            np.minimum.at(dist[j], which, np.hypot(x-j, y))
        if not exact:
            clipped += int((dist.max(axis=0) == radius).sum())
        phase = rng.random(m)
        dates = np.floor(dist*z + phase).astype(int)
        if horizon is not None:
            dates = np.minimum(dates, horizon)
        hist += np.bincount(abs(dates[1]-dates[0]), minlength=z+1)
    return hist, clipped
