"""Same hardware, two formerly separate quarters or an all-new itinerary."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from phase2.experiments.calibration import ROOT, Setup, replicate, series
from phase2.experiments.tables import dump

RULES = ("local", "common", "switch-1", "switch-2", "switch-3", "islands")


def plan():
    for n, runs in ((4096, 96), (16384, 24)):
        for align in (False, True):
            yield Setup("together" if align else "apart", n, 64,
                        policies=RULES, align=align), runs
    for a, label in [(None, "full"), (True, "together"), (False, "apart")]:
        yield Setup(f"unique-{label}", 4096, 64, never=True, align=a,
                    policies=("local", "common", "switch-1", "islands")), 24


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=ROOT/"results"/"islands")
    cli.add_argument("--workers", type=int, default=1)
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    summaries, raw = [], []
    with ProcessPoolExecutor(max_workers=args.workers) as workers:
        for setup, runs in plan():
            out = workers.map(replicate, ((setup, j) for j in range(runs)))
            data = [r for batch in out for r in batch]
            summaries.extend(series(data))
            raw.extend(r for r in data if r["t"] in (1, 2, 3, 4, 16, 64))
            print(setup.name, setup.n, runs, flush=True)
    dump(args.out, "series", summaries)
    dump(args.out, "sample", raw)


if __name__ == "__main__":
    main()
