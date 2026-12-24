"""Thresholded calendars, resets and feedback. No stochastic draws.

Run from the repository root with python -m phase2.experiments.calendar
"""
from __future__ import annotations

import argparse
from dataclasses import asdict
from math import exp
from pathlib import Path

import numpy as np

from phase2.experiments.tables import dump
from phase2.models.pulses import Event, Store, adjust, pending_cycle, soft_clock

ROOT = Path(__file__).resolve().parents[1]
S = Store(.6, 8.)
P = 2.
PERIOD = 3 * P
GAIN = .4
FIRST = (0., .2, 3.1)
FROZEN = (3.8, 4., 6.)   # after C at date 0, settled partial calendar


def itinerary() -> list[dict]:
    """First calendar. Clear q just after each new appointment is set."""
    base = adjust(S, FIRST, PERIOD, 120, GAIN)
    rows = []
    for e in base[:60]:
        cycle = pending_cycle(e, PERIOD)
        cal = S.calendar(cycle)
        history = adjust(S, FIRST, PERIOD, e.i+1+120, GAIN, reset_after=e.i)
        future = history[e.i+1:]
        if base[:e.i+1] != history[:e.i+1]:
            raise ArithmeticError("Reset changed its own past")
        first = next((i+1 for i, z in enumerate(future) if z.opened), None)
        if (first is not None) != cal.starts:
            raise ArithmeticError("Check horizon or pending appointments")
        rows.append(dict(
            event=e.i+1, source="ABC"[e.i%3], time=e.time, pre=e.pre, post=e.post,
            opened=int(e.opened), shift=e.shift,
            next1=e.pending[0], next2=e.pending[1], next3=e.pending[2],
            gap1=cycle[0], gap2=cycle[1], wrap=cycle[2],
            passive_peak=cal.peak, slack=cal.slack, harvest_cap=cal.harvest_bound,
            cold_start=int(cal.starts), first_after_clear=first,
            final_30=sum(z.opened for z in future[-30:]),
            hypothetical_full=int(cal.sustains),
        ))
    return rows


def steady(repairs: int, n: int = 120, *, gain: float = GAIN,
           width: float = 0., rule: str = "pair") -> list[Event]:
    """From the third regime. A receives an extra 0.25 for 'repairs' cycles."""
    return adjust(S, FROZEN, PERIOD, n, gain, previous=(0., S.B, 1.),
                  extra={3*j: .25 for j in range(repairs)}, rule=rule, width=width)


def actions() -> list[dict]:
    rows = []
    for nr in range(3):
        last = 0.
        for e in steady(nr)[:24]:
            gift = .25 if e.i % 3 == 0 and e.i < nr * 3 else 0.
            rows.append(dict(gifts=nr, event=e.i+1, source="ABC"[e.i%3],
                             time=e.time, gap=e.time-last, extra=gift,
                             input_before_threshold=e.pre+S.a+gift,
                             post=e.post, opened=int(e.opened), shift=e.shift,
                             next_from_here=e.pending[-1]))
            last = e.time
    return rows


def remove() -> list[dict]:
    rows = []
    for who in ("none", "A", "B", "C"):
        for duration in (("all",) if who == "none" else ("once", "all")):
            for start in (S.B, 0.):
                t, q, hits, total = 0., start, dict.fromkeys("ABC", 0), 0.
                for j in range(30):
                    for ident, offset in zip("ABC", FROZEN):
                        if who == ident and (not j or duration == "all"):
                            continue
                        nxt = j*PERIOD + offset
                        if j >= 20:
                            total += q * (1 - exp(t - nxt))
                        q, opened = S.pulse(q, nxt - t)
                        if j >= 20:
                            hits[ident] += int(opened)
                        t = nxt
                rows.append(dict(remove=who, duration=duration, initial=start,
                                 last_10_A=hits["A"], last_10_B=hits["B"],
                                 last_10_C=hits["C"], flow_per_cycle=total/10))
    return rows


def variants() -> list[dict]:
    """Explicitly competing local rules. Report finite horizons only."""
    rows = []
    scenarios = [("pair", i/20, 0.) for i in range(1, 19)]
    scenarios += [(r, GAIN, 0.) for r in ("fixed", "always", "prior", "current")]
    scenarios += [("pair", GAIN, w) for w in
                  (.001, .003, .005, .01, .0125, .015, .0175, .02, .025, .03,
                   .035, .04, .06, .08, .12, .2, .3)]
    for r, g, w in scenarios:
        for gifts in range(3):
            evs = steady(gifts, 6000, rule=r, gain=g, width=w)
            avg = {f"at_{n}": sum(e.opening for e in evs[n-30:n])/30
                   for n in (30, 300, 6000)}
            rows.append(dict(rule=r, gain=g, width=w, gifts=gifts, **avg))
    return rows


def softening() -> list[dict]:
    """A long run for the apparent partial calendar, with relative coordinates."""
    return [dict(width=w, **asdict(soft_clock(w, limit=8_000_000)))
            for w in (.04, .035, .03, .025, .02, .0175, .015, .0125)]


def delay() -> list[dict]:
    """A single externally shifted release. Subsequent dates unchanged."""
    offsets = np.arange(2000) / 1000
    rows = []
    for w in (0., .003, .01, .02, .03, .04, .06, .08, .15, .3):
        q = np.array([[0.], [S.B]])
        for _ in range(1000):
            q = S.response(q, P, w)
        low, high = q[:, 0]
        q = S.response(S.response(q, P+offsets, w), P-offsets, w)
        for _ in range(1000):
            q = S.response(q, P, w)
        # Classify with the midpoint of the two unperturbed reference states.
        # If those states are not separated, leave boundaries undefined.
        cut = (low + high) / 2
        separated = high - low > .1
        loss = offsets[q[1] < cut] if separated else []
        start = offsets[q[0] > cut] if separated else []
        rows.append(dict(width=w, low=low, high=high,
                         first_loss=min(loss) if len(loss) else None,
                         last_loss=max(loss) if len(loss) else None,
                         n_loss=len(loss) if separated else None,
                         first_start=min(start) if len(start) else None,
                         n_start=len(start) if separated else None,
                         max_inversion=float(np.max(q[0]-q[1]))))
    return rows


def cost() -> list[dict]:
    rows = []
    for k in (3, 4, 8, 16, 64, 256, 1024):
        fixed = S.calendar([P]*k)
        gap = .2
        guard = S.calendar([gap]+[(k*P-gap)/(k-1)]*(k-1))
        rows.append(dict(k=k, nominal_period=k*P, passive_peak=guard.peak,
                         slack=guard.slack, uniform=fixed.harvest_bound,
                         one_pair=guard.harvest_bound,
                         loss=fixed.harvest_bound-guard.harvest_bound,
                         fraction=1-guard.harvest_bound/fixed.harvest_bound))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "calendar")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for f in (itinerary, actions, remove, delay, variants, cost, softening):
        data = f()
        dump(args.out, f.__name__, data)
        print(f"{f.__name__}: {len(data)} rows", flush=True)


if __name__ == "__main__":
    main()
