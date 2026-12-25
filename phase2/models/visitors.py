"""Where can fresh probe results be used? Units c = site spacing = 1."""
from __future__ import annotations

from math import atanh, floor, hypot, inf, log1p, sinh, sqrt

from .questions import capacity


def correct(bits, probes, rounds):
    """Optimal probability for one threshold task when the round count is given."""
    if bits < 1 or min(probes, rounds) < 0:
        raise ValueError
    D = 1 << bits
    # The earlier model counts the final act in the budget, unlike note 55.
    return capacity(D, probes+1, min(rounds, probes), False)/D if rounds and probes else 1/D


def needed(bits, probes):
    """Fewest batches guaranteeing an answer under the threshold constraint."""
    D = 1 << bits
    for r in range(1, probes+1):
        if capacity(D, probes+1, r, False) == D:
            return r
    return inf


def reach(rounds, v, T):
    """Closest-approach limit (326), with free choice of date and no response floor."""
    if not (0 <= v < 1 and rounds >= 1 and T > 0):
        raise ValueError
    if v == 0:
        return T/(2*rounds)
    eta = atanh(v)
    return T/2*sinh(eta)/sinh(eta*rounds)


def reply(s, v, miss, delay, dwell=0.):
    """First possible answer. A straight line paused at closest approach for dwell.

    The flyby map is shifted on each side of the pause. In (327) use the
    expanded coefficients in terms of v so v=0 is valid too.
    """
    if not (0 <= v < 1 and min(miss, delay, dwell) >= 0):
        raise ValueError
    shift = max(-dwell/2, min(s+miss, dwell/2))
    z = s-shift
    d = 1-v*v
    outward = shift+((1+v*v)*z+2*hypot(v*z, miss*sqrt(d)))/d
    return max(s+delay, outward)


def width(rounds, v, miss, delay, dwell=0.):
    """Minimum total window by (329) for the paused trajectory."""
    if rounds < 0:
        raise ValueError
    half = max(miss, delay/2) if rounds % 2 else 0.
    for _ in range(rounds//2):
        half = reply(half, v, miss, delay, dwell)
    return 2*half


def stop_for(rounds, v, miss, delay, T):
    """Minimum pause to fit the rounds, or infinity if parking never suffices."""
    if T < rounds*max(2*miss, delay):
        return inf
    if width(rounds, v, miss, delay) <= T:
        return 0.
    lo, hi = 0., rounds*max(2*miss, delay)
    for _ in range(64):
        mid = (lo+hi)/2
        if width(rounds, v, miss, delay, mid) <= T:
            hi = mid
        else:
            lo = mid
    return hi


def capacity_interval(r, alpha, v, delay):
    """Guaranteed (two constructions) and necessary (316) sites per mobile responder.

    alpha = cT / site spacing. The lower bound assumes enough room on a
    cubic lattice and no constraint on acceleration. The upper is general.
    """
    if r < 1 or not (alpha > 0 and 0 <= v <= 1 and delay >= 0):
        raise ValueError
    if r*delay > alpha:
        return (0,)*4
    j = 2*log1p(v)/v if v else 2.
    g = 3*alpha/(r*j)
    block = (1+floor(alpha/(r*sqrt(3.))))**3
    sweep = floor((1+v*alpha)/(1+v*r*delay))
    tube = 8+6*v*alpha
    reaction = 4*alpha/(r*delay*j) if delay else inf
    mobile = min(tube+g**3, (2*g)**3+min(tube, reaction))
    return block, (1+alpha/r)**3, sweep, mobile


def trace(range_at, begin, end, delay, *, mode="overlap", limit=1000000):
    """Greedy causal schedule with continuous light propagation (c=1).

    Use a subluminal distance trajectory for the station. A ping from the
    site at s can turn at t if t-range_at(t)>=s. It is back at t+range_at(t).
    No symmetry/straight-line assumption. Optionally charge a non-overlapping
    local waiting time after the light has returned.
    """
    from scipy.optimize import brentq

    if delay < 0 or end < begin or mode not in ("overlap", "after"):
        raise ValueError
    s = begin
    for j in range(limit):
        if s > end or end-range_at(end) < s:
            return
        t = brentq(lambda t: (t-s)-range_at(t), s, end, xtol=1.e-15)
        light = t+range_at(t)
        u = max(s+delay, light) if mode == "overlap" else light+delay
        if u > end+2.e-13*max(abs(end), 1.):
            return
        if u <= s:
            raise ArithmeticError("singular instantaneous contact or resolution exhausted")
        yield s, t, light, u
        s = u
    raise ArithmeticError("too many responses for the requested limit")


def leg(v, acceleration, distance=1.):
    """Coordinate time per rest-to-rest leg of a specified length, speed at most v."""
    if not (distance > 0 and acceleration > 0 and 0 < v < 1):
        raise ValueError
    peak = min(v, sqrt(distance*acceleration))
    return distance/peak + peak/acceleration


def contact(t, v, power, half=1., miss=0.):
    """Distance to a site passed at t=0 with power-law approach on [-half,half].

    At |t|=half tangential speed = v for the underlying path. Both a turn
    at the site and a passage through it have this distance at zero offset.
    """
    return hypot(miss, v*half/power*(abs(t)/half)**power)


def leading_count(v, power, half, delay, additive=False):
    """Leading asymptotic for delay->0, zero-offset motion as in note 58."""
    from math import log, pi, sin

    if power == 1:
        return log(half/delay)/atanh(v)
    if power < 1:
        raise ValueError
    length = half*(delay*power/(2*v*half))**(1/power)
    factor = (pi/power)/sin(pi/power) if additive else power/(power-1)
    return 2*length/delay*factor
