"""Physical-time communication comparisons. Run as python -m phase2.experiments.reports."""
from __future__ import annotations

import argparse
from math import ceil, exp, sqrt
from pathlib import Path

import numpy as np

from phase2.experiments.tables import dump
from phase2.models.reports import Alerts, Setting, Step

ROOT = Path(__file__).resolve().parents[1]
MISS = .1
SEED = 220124048


def power_period(i: int) -> int:
    """ceil(sqrt(10**i)), exactly for the integral cases in these tables."""
    return ceil(sqrt(10**i))


def rates() -> list[dict]:
    rows = []
    for i in range(1, 9):
        r = 10.**-i
        s = Setting(r)
        b = power_period(i)
        backup = power_period(i + 1)
        blind, _ = s.scheduled(b).stationary()
        only, _ = Alerts(s, MISS).period().stationary()
        with_backup, _ = Alerts(s, MISS).period(backup).stationary()
        direct, _ = Alerts(s, 0.).period().stationary()
        copies, _ = Alerts(s, MISS**i).period(power_period(2*i)).stationary()
        repeated, x = s.fresh(MISS).stationary()
        rows.append(dict(
            rho=r, mean_time_over_p=10**i, blind_every_pairs=b, blind=blind,
            reliable=direct, lossy_only=only, backup_every_pairs=backup,
            lossy_backup=with_backup, simultaneous_copies=i,
            copies_every_pairs=power_period(2*i), copies_backup=copies,
            fresh=repeated, fresh_transmissions_per_pulse=x[1]/2,
            fresh_standby_margin_to_backup=with_backup-repeated))
    return rows


def ranges() -> list[dict]:
    """Zero misses. Compare a feasible remote protocol with a feasible blind one."""
    rows = []
    for i in (2, 4, 6, 8):
        s = Setting(10.**-i)
        M = power_period(i)
        blind, _ = s.scheduled(M).stationary()
        # At 2R/v = D, R/R* = D * sqrt(rho) / p.
        for requested in (0., .01, .03, .1, .25, .5, 1., 2., 4., 8.):
            delay = requested*s.p*M
            a = Alerts(s, 0., delay)
            remote, _ = a.period().stationary()
            rows.append(dict(rho=s.rho, delay=delay, relative_distance=requested,
                             epoch_pairs=a.L, remote=remote, blind=blind,
                             remote_to_blind=remote/blind))
    return rows


def simulate(s: Setting, mode: str, miss: float, delay: float,
             every: int | None, epochs: int, trials: int,
             rng: np.random.Generator) -> tuple[float, float]:
    """Independent event-level simulation. No moment matrices or stationarity.

    Only the first shock in a gap can reduce its useful flow, but a later
    shock can still be the first to be reported. Generate the first of
    each kind independently, using Poisson thinning for one-shot alarms.
    """
    L = max(1, ceil(delay/(2*s.p)))
    register = [np.zeros(trials, dtype=bool) for _ in range(1 + int(delay > 0.))]
    q = np.full(trials, s.store.B)
    work = np.zeros(trials)
    rate = s.rho/s.p
    for j in range(epochs):
        if mode == "fresh":
            repair = (q < s.store.B) & (rng.random(trials) >= miss)
        elif mode == "blind":
            repair = np.zeros(trials, dtype=bool)
        elif mode == "reports":
            repair = register.pop(0)
        else:
            raise ValueError(mode)
        if every is not None and j % every == 0:
            repair[:] = True
        alarm = np.zeros(trials, dtype=bool)
        for i in range(2*L):
            gap = np.where(repair, (s.big if not i else s.s), s.p) if i < 2 else s.p
            if mode == "reports":
                seen = (rng.exponential(1./(rate * (1.-miss)), trials)
                        if miss < 1. else np.inf)
                lost = rng.exponential(1./(rate * miss), trials) if miss else np.inf
                alarm |= seen < gap
                u = np.minimum(seen, lost)
            else:
                u = rng.exponential(1./rate, trials)
            work += q * (1. - np.exp(-np.minimum(gap, u)))
            y = np.where(u < gap, 0., q * np.exp(-gap)) + s.store.a
            q = np.where(y < 1., y, s.store.B)
        if mode == "reports":
            register.append(alarm)
    losses = 1. - work / (2 * L * epochs * s.ideal)
    return float(np.mean(losses)), float(np.std(losses, ddof=1) / sqrt(trials))


def plan(s: Setting, mode: str, miss: float, delay: float, every: int | None) -> Step:
    if mode == "fresh":
        return s.fresh(miss)
    if mode == "reports":
        return Alerts(s, miss, delay).period(every)
    return s.scheduled(every)


def checks() -> list[dict]:
    rows = []
    cases = [
        (.02, "blind", 0., 0., 8),
        (.02, "reports", 0., 0., None),
        (.02, "reports", .1, 0., None),
        (.02, "reports", .1, 0., 16),
        (.02, "reports", .1, 7., 8),
        (.02, "reports", 0., 12., None),
        (.02, "fresh", .1, 0., None),
        (.001, "reports", .1, 0., None),
        (.001, "reports", .1, 0., 100),
        (.001, "fresh", .1, 0., None),
    ]
    for i, (rho, mode, miss, d, every) in enumerate(cases):
        s = Setting(rho)
        a = plan(s, mode, miss, d, every)
        target = 512 if rho >= .01 else 2400
        L = max(1, ceil(d/(2*s.p)))
        cycles = ceil(target/a.pulses)
        epochs = cycles*(every or 1)
        trials = 6000
        exact = a.repeat(cycles).finite()
        stationary = a.stationary()[0]
        rng = np.random.Generator(np.random.PCG64([SEED, i]))
        sim, se = simulate(s, mode, miss, d, every, epochs, trials, rng)
        rows.append(dict(rho=rho, mode=mode, miss=miss, delay=d, every_epochs=every,
                         n=epochs*2*L, trials=trials, stationary=stationary,
                         finite=exact, simulation=sim, se=se, deviation_se=(sim-exact)/se))
    return rows


def jump_loss(s: Setting, dates: np.ndarray, heard: np.ndarray, pairs: int) -> float:
    """Replay every actual interruption and its possible response.

    Inputs are absolute times, not per-gap indicators. Skip uninterrupted
    ordinary runs using the exact sum of passive/fully charged harvests.
    """
    p, a, B = s.p, s.store.a, s.store.B
    events = {}
    respond = set()
    for t, flag in zip(dates, heard):
        pair = int(t // (2*p))
        events.setdefault(pair, []).append(float(t) - 2*p*pair)
        if flag and pair + 1 < pairs:
            respond.add(pair + 1)
    q, deficit, j = B, 0., 0
    passive = s.store.cold_equal(p)
    for b in sorted(set(events) | respond | {pairs}):
        n = 2*(b - j)
        if n and q < B:
            if not q < 1.:
                raise ArithmeticError("An intermediate post-pulse state was not expected")
            decay = exp(-n*p)
            total = n*a + (q-passive)*(1-decay)
            deficit += n*s.ideal - total
            q = passive + (q-passive)*decay
        if b == pairs:
            break
        start = 0.
        for dt in ((s.big, s.s) if b in respond else (p, p)):
            hit = min((t-start for t in events.get(b, ()) if start <= t < start+dt),
                      default=dt)
            deficit += s.ideal - q*(1-exp(-hit))
            y = a if hit < dt else q*exp(-dt)+a
            q = B if y >= 1. else y
            start += dt
        j = b + 1
    return deficit/(2*pairs*s.ideal)


def longcheck() -> list[dict]:
    """Additional post hoc check of a plateau as true events become very rare."""
    s = Setting(1.e-6)
    trials, pairs = 8000, 150_000_000
    rng = np.random.Generator(np.random.PCG64([SEED, 1731]))
    losses = np.empty(trials)
    count = 0
    for k in range(trials):
        n = rng.poisson(2*s.rho*pairs)
        count += n
        dates = rng.uniform(0., 2*s.p*pairs, size=n)
        heard = rng.random(n) >= MISS
        losses[k] = jump_loss(s, dates, heard, pairs)
    op = Alerts(s, MISS).period()
    theory = op.repeat(pairs).finite()
    se = losses.std(ddof=1)/sqrt(trials)
    return [dict(rho=s.rho, miss=MISS, pulses_each=2*pairs,
                 trials=trials, actual_total_shocks=count,
                 stationary=op.stationary()[0], finite=theory, simulation=losses.mean(),
                 se=se, deviation_se=(losses.mean()-theory)/se,
                 zero_rate_limit_after_steady=MISS*(1-s.store.a/s.ideal))]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "reports")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for f in (rates, ranges, checks, longcheck):
        data = f()
        dump(args.out, f.__name__, data)
        print(f"{f.__name__}: {len(data)} rows", flush=True)


if __name__ == "__main__":
    main()
