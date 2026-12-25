"""Exploratory range controls after inspecting the four original cutoffs.

Only the uniform-sphere calculation and the bend need no CNS5 catalogue.
"""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.constants import light_year, parsec

from experiments import cns5
from ..models.witnesses import thin
from ..models.ellipse import Lottery, links
from .ellipse import SPARE, OUT
from .tables import dump


PC = parsec/light_year
SEED = 209882
SHIFTS = ("homogeneous", "directions", "parallax")


def bend(n):
    r = (4*n)**2
    b = np.sqrt(r)
    z = (np.arange(n)-(n-1)/2)*3
    return np.array([(r, -b, 0), (2*r, 0, 0)]+[(3*r, b, h) for h in z])


def turn():
    for n in (2, 10, 50, 200):
        for a in (.75, 1.2):
            g = links(bend(n), a)
            early = g.individual()
            m = g.samples(early)
            if g.inward or (m[2:] != (a == .75)).any():
                raise ArithmeticError("rays did not separate")
            yield dict(followers=n, spare=a, early=early.sum(), followed=m[2:].sum(),
                       correct_two=1-.5*early.mean())


def positions(source, rep, data):
    if source == "catalogue":
        return cns5.coordinates(data)*PC
    rng = np.random.default_rng([SEED, SHIFTS.index(source), rep])
    if source == "parallax":
        plx = rng.normal(data[:, 6], data[:, 7])
        while np.any(plx <= 0):
            ix = plx <= 0
            plx[ix] = rng.normal(data[ix, 6], data[ix, 7])
        return cns5.coordinates(data, plx=plx)*PC
    unit = rng.normal(size=(5013, 3))
    unit /= np.linalg.norm(unit, axis=1)[:, None]
    if source == "directions":
        return unit*(1000.*PC/data[:, 6:7])
    return unit*(25.*PC*rng.random((5013, 1))**(1./3.))


def control(args):
    source, rep, data = args
    x = positions(source, rep, data)
    subset = thin(x, 1., np.argsort(np.linalg.norm(x, axis=1), kind="stable"))
    g = links(x[subset], SPARE[-1])
    if g.inward:
        raise ArithmeticError("inward edge on thinned field")
    lot = Lottery.make(8, int(g.capacity.max()))
    last = np.array_split(np.arange(len(g)), 4)[-1]
    rows = []
    for reach in [*range(1, 91), np.inf]:
        case = g.restrict(reach=reach)
        early = case.individual()
        heard = case.samples(early)
        p = lot.accuracy(heard)
        rows.append(dict(source=source, rep=rep, n=len(g),
                         reach=reach if np.isfinite(reach) else "all",
                         early=early.sum(), mean=p.mean(), outer=p[last].mean(),
                         unassisted=early[last].sum(), reports=heard[last].mean()))
    for a in (1.25, 1.75):
        case = g.restrict(a)
        early = case.individual()
        heard = case.samples(early)
        p = lot.accuracy(heard)
        rows.append(dict(source=source, rep=rep, n=len(g), reach=f"full_{a}",
                         early=early.sum(), mean=p.mean(), outer=p[last].mean(),
                         unassisted=early[last].sum(), reports=heard[last].mean()))
    return rows


def main():
    cmd = ArgumentParser(description=__doc__)
    cmd.add_argument("--catalogue", type=Path)
    cmd.add_argument("--out", type=Path, default=OUT)
    cmd.add_argument("--workers", type=int, default=1)
    args = cmd.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    dump(args.out, "bend", list(turn()))
    cases = [(SHIFTS[0], i, None) for i in range(32)]
    if args.catalogue:
        a = cns5.verify(args.catalogue.read_bytes())
        a = a[(a[:, 6] >= 40) & (np.isnan(a[:, 1]) | (a[:, 2] == 1))]
        cases += [("catalogue", 0, a)]
        cases += [(mode, i, a) for mode in SHIFTS[1:] for i in range(32)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = list(pool.map(control, cases))
    dump(args.out, "sphere", sum(rows[:32], []))
    if args.catalogue:
        dump(args.out, "range", sum(rows[32:], []))


if __name__ == "__main__":
    main()
