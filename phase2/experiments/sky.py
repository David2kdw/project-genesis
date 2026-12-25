"""Common calendars, different fates of an entire cohort. Notes 49–52."""
from __future__ import annotations

import argparse
from math import exp, inf, isfinite, log, log1p, pi, sqrt
from pathlib import Path

from scipy.integrate import quad
from scipy.special import zeta

from ..models.sky import L, TASKS, EDGE, Sky
from .tables import dump

OUT = Path(__file__).resolve().parents[1]/"results"/"sky"
LATE = (12, 16, 24, 32, 64, 128, 256, 512, 1024)
DATES = (1, 2, 3, 4, 5, 6, 8)+LATE
RATES = (-1., -.75, -.5, -.25, 0., .25, .5, .75, 1.)


def outcomes(sky, n):
    for task in TASKS:
        y, m = sky.first(n, task)
        # log10 of the unrounded solution s, not of the stored integer m
        location = (y+log(n+16)+log1p(-16*exp(-y)/(n+16)))/log(10)
        yield dict(beta=sky.beta, k=sky.k, n=n, task=task, possible=int(isfinite(y)),
                   m=m if m is not None else "", log10_continuous_m=location,
                   ln_z_ratio=y, log_age_ratio=sky.log_age(m)/sky.log_age(n) if m else "")


def span(sky):
    """A descendant handoff starts at 1. The next can start when it finishes."""
    n = 1
    for j in range(1, 1025):
        y, m = sky.first(n, "descendants")
        yield dict(beta=sky.beta, k=sky.k, round=j, start=n, first_end=m or "",
                   by_1024=int(m is not None and m <= 1024),
                   possible=int(isfinite(y)), ln_z_ratio=y)
        if not m or m > 1024:
            break
        n = m


def share_bounds(a, b, n):
    """Spatial bounds in (294) and calendar-only bound (273) at k=0."""
    calendar = Sky(0., b, a)
    z = n+16
    F = calendar.slack(n, inf, "collect")+calendar.radius(n)
    volume = 4*pi/(3*EDGE**3)
    cell = 2.**(-n)
    if F+cell >= EDGE/2:
        raise ValueError("centre sphere too large")
    # Sum (289) over all future unit steps, dividing each by 2**floor(s).
    small = 2**(1-n/2)/(1-1/sqrt(2))
    def summed(r):
        return 2**r*(zeta(a, z+r)+b*zeta(a+1, z+r))+small*2**(r/2)
    tail = quad(summed, 0., 1., epsabs=1e-14, epsrel=1e-13)[0]
    return dict(alpha=a, beta=b, n=n, F=F, radius_cells_log10=(log(F)+n*L)/log(10),
                lower=volume*max(F-cell, 0.)**3, upper=volume*(F+cell)**3,
                limit_scaled=volume/(a-1)**3, power=3*(a-1),
                schedule_bound=min(1., (cell+2*tail/(EDGE*L))**3))


def main(root=OUT):
    root.mkdir(parents=True, exist_ok=True)
    batch, relay, bands, checks = [], [], [], []
    for b in (0., 1.):
        for k in RATES:
            sky = Sky(k, b)
            relay.extend(span(sky))
            for n in DATES:
                batch.extend(outcomes(sky, n))
                speed, margin = sky.motion(n)
                checks.append(dict(beta=b, k=k, n=n, age_log10=sky.log_age(n)/log(10),
                              radial_span_log10=(n*L+log1p(-2.**(-n)))/log(10),
                              edge_speed=speed, speed_margin=margin, w=-1+2*sky.epsilon(n)/3))
        for a in (1.5, 1.75, 2.):
            bands.extend(share_bounds(a, b, n) for n in LATE)
    dump(root, "answers", batch)
    dump(root, "relays", relay)
    dump(root, "fraction", bands)
    dump(root, "photos", checks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    main(parser.parse_args().out)
