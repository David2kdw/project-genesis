"""Independent audit on every deadline of the selected nearby-star experiment.

Stores a vector of early/late decisions per station over the *whole* sweep.
Uses direct timing and extended precision to reconstruct the sorted edges.
Peak memory about 0.6 GB with 4845 points and 93927 events.
"""
from argparse import ArgumentParser
from pathlib import Path
from collections import Counter

import numpy as np

from ..models.ellipse import links, sweep, Step
from .ellipse import SPARE, catalogue
from .tables import dump


def check(x):
    top = SPARE[-1]
    g0 = links(x, top)
    cloud = x.astype(np.longdouble)
    r = np.sqrt((cloud**2).sum(axis=1))
    # Keep identities fixed when equal tabulated parallaxes lead to norms
    # differing only by roundoff. Recompute all path lengths independently.
    order = np.argsort(np.linalg.norm(x, axis=1), kind='stable')
    cloud, r = cloud[order], r[order]
    edges = []
    for j in range(len(r)):
        distances = np.sqrt(((cloud[:j]-cloud[j])**2).sum(axis=1))
        if (distances <= top).any():
            raise ValueError("inward edges require another method")
        delays = 3 + r[:j] + distances - (3 + r[j])
        for i in np.flatnonzero(delays <= top):
            edges.append((delays[i], int(i), j, distances[i]))
    edges.sort()
    for reach in (10, 20, 40, np.inf):
        g = g0.restrict(reach=reach)
        selected = [e for e in edges if e[3] <= reach]
        incoming = [[] for _ in r]
        for p, ((a, i, j, d), u, v) in enumerate(zip(selected, g.tail, g.head, strict=True)):
            if i != u or j != v or abs(a-g.slack[p]) > 1.e-11 or (p and a == selected[p-1][0]):
                raise ArithmeticError("ordered arc mismatch")
            incoming[j].append((i, p+1))
        n = len(selected)
        early = []
        change = [Counter() for _ in range(n)]
        start, stop, inc, dec = np.zeros((4, n), int)
        for line in incoming:
            counts = np.zeros(n+1, np.int32)
            for i, event in line:
                counts[event:] += early[i][event:]
            early.append(counts == 0)
            for p in np.flatnonzero(counts[1:] != counts[:-1]):
                before, after = map(int, counts[p:p+2])
                change[p][before] -= 1
                change[p][after] += 1
                start[p] += after == 0
                stop[p] += before == 0
                inc[p] += after > before
                dec[p] += after < before
        for p, (a, step) in enumerate(zip(g.slack, sweep(g), strict=True)):
            if step != Step(a, 1, start[p], stop[p], inc[p], dec[p], change[p]):
                raise ArithmeticError((p, step))
        yield dict(reach="all" if not np.isfinite(reach) else reach, n=len(x),
                   events=n, decisions=(n+1)*len(x), altered=(start+stop).sum(),
                   changed_samples=(inc+dec).sum(), inconsistent=0)


if __name__ == "__main__":
    cmd = ArgumentParser(description=__doc__)
    cmd.add_argument("--catalogue", type=Path, required=True)
    cmd.add_argument("--out", type=Path, required=True)
    args = cmd.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    dump(args.out, "audit", list(check(catalogue(args.catalogue.read_bytes()))))
