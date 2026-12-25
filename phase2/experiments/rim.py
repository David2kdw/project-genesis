"""A change of range versus a change of plans on the same Poisson skies."""
from __future__ import annotations

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from ..models.ellipse import Lottery
from ..models.rim import Sites
from .tables import dump

OUT = Path(__file__).resolve().parents[1] / "results" / "rim"
SEED = 963105
REPS = 16
DENSITY = .005
RADII = (64, 128, 256, 512)
CHOICES = (2, 8, 32)


def sample_cloud(rep):
    """One large ball, uniformly marked. All smaller balls are restrictions."""
    rng = np.random.default_rng([SEED, rep])
    R = RADII[-1]
    n = rng.poisson((4*np.pi/3)*DENSITY*R**3)
    r = np.cbrt(np.sort(rng.uniform(0, R**3, n)))
    d = rng.normal(size=(n, 3))
    d /= np.linalg.norm(d, axis=1)[:, None]
    return r, d, rng.random(n)-.5


def measures(trials):
    longest = int(trials.extended.max())
    tabs = {k: Lottery.make(k, longest).accuracy(np.arange(longest+1)) for k in CHOICES}

    def describe(lo, hi):
        n = hi-lo
        used = np.bincount(trials.heard[lo:hi])
        held = np.bincount(trials.extended[lo:hi])
        row = dict(n=n, early=trials.early[lo:hi].sum(),
                   reports=trials.heard[lo:hi].sum(), held_reports=trials.extended[lo:hi].sum())
        for k, p in tabs.items():
            row["p"+str(k)] = p[:len(used)]@used / n if n else ""
            row["kept"+str(k)] = p[:len(held)]@held / n if n else ""
        return row

    return describe


def case(rep):
    r, d, marks = sample_cloud(rep)
    sky, rings = [], []
    for R in RADII:
        n = int(np.searchsorted(r, R, side="right"))
        sites = Sites(r[:n], d[:n])
        bins = np.searchsorted(r[:n], np.linspace(0., R, 41), side="right")
        L = int(R/4)
        configs = [("all", np.inf, None), ("bounded", L, None)]
        if R == 256:
            for c in (1.25, 2.):
                configs.append(("factor"+str(c), L, c**marks[:n]))
        for rule, reach, gains in configs:
            trial = sites.run(reach, gains)
            describe = measures(trial)
            key = dict(rep=rep, radius=R, rule=rule)
            sky.append(dict(**key, **describe(0, n)))
            for j, (lo, hi) in enumerate(zip(bins, bins[1:])):
                rings.append(dict(**key, band=j, **describe(lo, hi)))
    return sky, rings


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUT)
    p.add_argument("--workers", type=int, default=1)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        skies, rings = zip(*pool.map(case, range(REPS)))
    dump(a.out, "skies", sum(skies, []))
    dump(a.out, "rings", sum(rings, []))


if __name__ == "__main__":
    main()
