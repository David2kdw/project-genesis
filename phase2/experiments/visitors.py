"""Visits and flybys. Per-site guarantees and response counts in notes 55-58."""
from __future__ import annotations

import argparse
from pathlib import Path

from ..models.visitors import (capacity_interval, contact, correct, leading_count, needed,
                               reach, stop_for, trace, width)
from .tables import dump

OUT = Path(__file__).resolve().parents[1]/"results"/"visitors"
V = .25
D = .002
T = 32.
SCALE = 10**7


def integer_schedule():
    """Stay under d(t) <= t*t/4 + 1/2000 for each of eight encounters.

    The chosen turn and return are rounded out. The traveller may hold the
    signal if closer than the worst case. The 1/500 reaction time is extra.
    All dates are integer ticks relative to closest approach at a corner.
    """
    s = -SCALE//4
    end = SCALE//4
    j = 0
    while True:
        # t-s >= .25*t*t + .0005, written in tick units without rounding.
        def surplus(t):
            return 4*SCALE*(t-s-SCALE//2000)-t*t

        lo, hi = s, end
        if surplus(hi) < 0:
            return
        while hi-lo > 1:
            mid = (lo+hi)//2
            if surplus(mid) < 0:
                lo = mid
            else:
                hi = mid
        assert surplus(hi) >= 0 > surplus(hi-1)
        u = 2*hi-s+SCALE//500
        if u > end:
            return
        j += 1
        yield dict(step=j, scale=SCALE, send=s, turn=hi, home=2*hi-s, act=u)
        s = u


def flight():
    guarantee = needed(96, 120)
    for r in (1, 2, 6, 12, 16, 32, 36, 37, 38, 48, 62, 63, 64, 96, 120):
        yield dict(rounds=r, success_at_most=correct(96, 120, r),
                   can_guarantee=int(r >= guarantee), b_delay_zero=reach(r, V, T),
                   full_window=width(r, V, 0., D),
                   pause=stop_for(r, V, 0., D, T))


def comparisons():
    for v in (.03125, .125, .25, .875):
        for delay in (0., .002, .25):
            for T in (16, 128, 1024, 8192):
                for r in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096):
                    block, fixed, sweep, mobile = capacity_interval(r, T, v, delay)
                    yield dict(speed=v, delay=delay, T=T, r=r, fixed_block=block,
                               fixed_bound=fixed, sweep=sweep, mobile_bound=mobile)


def dynamics():
    for p in (1, 2, 3):
        for d in (1/100, 1/500, 1/1000, 1/5000, 1/10000, 1/50000, 1/100000, 1/500000):
            for mode in ("overlap", "after"):
                j = sum(1 for _ in trace(lambda t: contact(t, V, p, .5), -.5, .5, d, mode=mode))
                lead = leading_count(V, p, .5, d, mode == "after")
                yield dict(power=p, delay=d, mode=mode, turns=j, leading=lead, ratio=j/lead)


def main(out):
    out.mkdir(exist_ok=True, parents=True)
    for key, get in (("brake", integer_schedule), ("pass", flight), ("size", comparisons),
                     ("slow", dynamics)):
        dump(out, key, list(get()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    main(parser.parse_args().out)
