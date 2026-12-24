"""Which histories yield working waveforms? K finite, writes happen at emission."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from itertools import groupby
from pathlib import Path
from statistics import mean, median

import numpy as np

from phase2.experiments.tables import dump
from phase2.models.sweep import BASE, OFF, HIGH, Setup, diagnostic, generation, success

ROOT = Path(__file__).resolve().parents[1]
SEED = 220124072
REPEATS = 128
STEPS = (4, 8, 16, 32, 64, 128, 256, 512, HIGH)


@dataclass(frozen=True)
class Arm:
    name: str
    setup: Setup = Setup()
    levels: tuple = STEPS
    period: int = 60


# No grid or schedule is chosen by the program in response to observed outcomes.
ARMS = (
    Arm("steps"),
    Arm("easy", levels=(4,)*8+(HIGH,)),
    Arm("middle", levels=(16,)*8+(HIGH,)),
    Arm("direct", levels=(HIGH,)*9),
    Arm("swap", levels=(4, 8, 16, 64, 32, 256, 128, 512, HIGH)),
    Arm("small", Setup(capacity=256)),
    Arm("fast", period=15),
    Arm("long", period=120),
    Arm("local", Setup(redraw=0.)),
    Arm("local_width", Setup(width_redraw=0.)),
    Arm("only_width_jump", Setup(redraw=0., width_redraw=.005)),
    Arm("unrelated", Setup(break_descent=True)),
    Arm("no_reference", Setup(no_reference=True)),
    Arm("offset_grid", Setup(grid=OFF)),
    Arm("loss", Setup(transmission=.85)),
)


def generator(*parts):
    return np.random.Generator(np.random.PCG64([SEED, *parts]))


def simulate(index, rep, collect=True):
    arm = ARMS[index]
    s = arm.setup
    x = s.grid.blank(s.capacity)
    rng = generator(1, index, rep)
    rows = []
    for stage, level in enumerate(arm.levels):
        low = x.shape[1]
        for tick in range(1, arm.period+1):
            x, sent, raw = generation(x, level, s, rng)
            low = min(low, x.shape[1])
            if not raw:
                break
        if collect:
            item = dict(arm=arm.name, replica=rep, stage=stage+1, m=level, cycles=tick,
                        minimum=low, last_sent=sent, last_success=raw,
                        fraction=x.shape[1]/s.capacity)
            d = diagnostic(x, s.grid)
            if d is None:
                d = dict.fromkeys(diagnostic(s.grid.blank(1), s.grid))
                d["emitters"] = 0
            rows.append(item | d)
        if not raw:
            break
    return x, rows


def piece(payload):
    index, lo, hi = payload
    return [r for j in range(lo, hi) for r in simulate(index, j)[1]]


def overview(rows):
    out = []
    for arm, group in groupby(rows, key=lambda r: r["arm"]):
        last = {}
        for r in group:
            last[r["replica"]] = r
        ends = list(last.values())
        f = [r["fraction"] for r in ends]
        live = [r for r in ends if r["emitters"]]
        out.append(dict(arm=arm, trials=len(f), survive=len(live),
                        half=sum(z >= .5 for z in f), mean_fraction=mean(f),
                        median_end_stage=median(r["stage"] for r in ends),
                        live_width=mean(r["mean_width"] for r in live) if live else None,
                        live_ready=mean(r["ready"] for r in live) if live else None,
                        live_positive=mean(r["positive"] for r in live) if live else None))
    return out


def landscape():
    rows = []
    w = np.arange(1, 25)[:, None, None, None]
    for label, grid in [("base", BASE), ("offset", OFF)]:
        for m in (2,) + STEPS:
            q = success(m, grid)
            r = q*(24//w)
            for width, part in enumerate(r, 1):
                rows.append(dict(grid=label, m=m, width=width, types=part.size,
                                 best=float(part.max()),
                                 best_no_reference=float(part[:, :, 0].max()),
                                 num_best=int((part == part.max()).sum()),
                                 grows=int((part > 1.).sum())))
    return rows


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=ROOT/"results"/"paths")
    cli.add_argument("--workers", type=int, default=1)
    cli.add_argument("--repeats", type=int, default=REPEATS)
    args = cli.parse_args()
    if args.repeats < 1 or args.workers < 1:
        cli.error("positive workers and repeats required")
    args.out.mkdir(parents=True, exist_ok=True)
    dump(args.out, "landscape", landscape())
    tasks = [(j, lo, min(lo+4, args.repeats))
             for j in range(len(ARMS)) for lo in range(0, args.repeats, 4)]
    rows = []
    with ProcessPoolExecutor(args.workers) as pool:
        last = None
        for batch in pool.map(piece, tasks):
            rows.extend(batch)
            if batch[0]["arm"] != last:
                last = batch[0]["arm"]
                print("Collecting", last, flush=True)
    dump(args.out, "paths", rows)
    dump(args.out, "summary", overview(rows))


if __name__ == "__main__":
    main()
