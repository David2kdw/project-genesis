"""Light-cone schedules for plausible positions, with geometric controls.

Run from the repository root. CNS5 optional, never fetched by this code.
Only aggregate tables are exported. See literature/notes/sky.md for sources.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
from scipy.constants import light_year, parsec
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist

from experiments import cns5
from ..models.witnesses import earliest, forgetting, thin
from .tables import dump

OUT = Path(__file__).resolve().parents[1] / "results" / "witnesses"
PC = parsec/light_year
SEED = 467814
REPS = 16


def line(out):
    data = []
    for n in (2, 11, 51, 101):
        s = earliest(4.*np.arange(1, n+1)[:, None], 1.)
        for beta in (0., .25, .5, .75, 1.):
            p, cost = forgetting(s.delay + beta*s.radius, .1)
            data.append(dict(n=n, spacing=4, tau=1, beta=beta, span=s.span,
                             largest_pair=s.pair_only.max(), bit_years=s.delay.sum(),
                             asymptotic_cost=cost, p_near=p[0], p_far=p[-1]))
    dump(out, "line", data)


def check_bound(x, s, path):
    length = np.linalg.norm(np.diff(x[path], axis=0), axis=1).sum()
    radial = s.radius[path[-1]]-s.radius[path[0]]
    return 2*s.tau*(len(path)-1) - length + radial


def check_main(x, s, out):
    """Second solver. Iterate full edge inequalities from zero reception age."""
    delay = np.zeros(len(x))
    passes = []
    k = 0
    while True:
        trial = delay.copy()
        for start in range(0, len(x), 128):
            block = slice(start, start+128)
            d = cdist(x[block], x)
            excess = d + s.radius[block, None] - s.radius[None, :]
            j = np.arange(len(d))
            excess[j, start+j] = np.inf
            trial[block] = np.maximum(trial[block], np.max(delay+2*s.tau-excess, axis=1))
        k += 1
        change = float(np.abs(delay-trial).max())
        delta = float(np.abs(s.delay-trial).max())
        passes.append(dict(pass_number=k, changed_by=change, agree_within=delta,
                           largest=trial.max(), bit_years=trial.sum()))
        delay = trial
        if change < 1.e-10:
            break
        if k >= len(x):
            raise ArithmeticError("no convergence")
    if delta > 1.e-9:
        raise ArithmeticError("iterated closure and Dijkstra disagree")
    dump(out, "crosscheck", passes)


def summarize(tbl, x, s, mode, rep=0):
    p = s.path()
    if not np.isclose(check_bound(x, s, p), s.span, atol=1.e-9, rtol=0):
        raise ArithmeticError("path failed to certify lower bound")
    if s.pair_only.max() > 2*s.tau+1.e-9:
        raise ArithmeticError("pair cost")
    pair = float(s.pair_only.max())
    tbl.append(dict(mode=mode, rep=rep, tau=s.tau, n=len(x), pair=pair,
                    span=s.span, span_over_pair=s.span/pair if pair else "",
                    path_edges=len(p)-1, all_same_date=np.ptp(s.radius),
                    bit_years=s.delay.sum(), same_date_years=(s.radius.max()-s.radius).sum(),
                    single_edge_years=s.pair_only.sum(), median=np.median(s.delay),
                    p90=np.quantile(s.delay,.90), at_end=int((s.delay < 1.e-10).sum()),
                    longer_than_pair=int((s.delay > 2*s.tau+1.e-10).sum())))


def main_tables(x, s, out):
    check_main(x, s, out)
    removals = []
    for limit in (2, 4, 6, 8, 10, 12, 15, 18):
        paths = s.disjoint(limit)
        if len(set(j for path in paths for j in path)) != sum(map(len, paths)):
            raise ArithmeticError
        if not all(check_bound(x,s,p) > limit for p in paths):
            raise ArithmeticError
        # Keeping just the stations needing <=limit gives a feasible subfamily.
        removals.append(dict(target=limit, min_omit_at_least=len(paths),
                             enough_to_omit=int((s.delay > limit).sum())))
    dump(out, "omissions", removals)
    ages = []
    quartiles = np.array_split(np.argsort(s.radius, kind="stable"), 4)
    for beta in (0., .1, .2, .25, .3, .5, .75, 1.):
        w = s.delay + beta*s.radius
        p, cost = forgetting(w, .10)
        if abs(p.mean()-.1) > 1.e-8:
            raise ArithmeticError("budget exceeded")
        for j, idx in enumerate(quartiles, 1):
            ages.append(dict(beta=beta, group=j, n=len(idx),
                             mean_distance=s.radius[idx].mean(),
                             mean_received_ago=s.delay[idx].mean(),
                             mean_emitted_ago=s.lookback[idx].mean(), error=p[idx].mean(),
                             overall_error=p.mean(), total_cost=cost,
                             full_cost=w.sum()))
    dump(out, "older", ages)


def by_r(x):
    return np.argsort(np.linalg.norm(x, axis=1), kind="stable")


def analyze(data, out):
    a = cns5.verify(data)
    a = a[a[:, 6] >= 40]
    raw = cns5.coordinates(a)*PC
    a = a[np.isnan(a[:,1]) | (a[:,2] == 1)]
    x = cns5.coordinates(a)*PC
    base, controls = [], []

    def sample(tgt, mode, points, tau=1., rep=0, order=None):
        if order is None:
            order = by_r(points)
        sub = points[thin(points, tau, order)]
        s = earliest(sub, tau)
        summarize(tgt, sub, s, mode, rep)
        return sub, s

    for name, cloud in (("all", raw), ("primary", x)):
        nearest = cKDTree(cloud).query(cloud, k=2)[0][:,1].min()
        tau = nearest/2*(1-1.e-8)  # place just inside the feasible side
        summarize(base, cloud, earliest(cloud, tau), "no_thinning_"+name)

    fixed, one = sample(base, "near", x)
    main_tables(fixed, one, out)
    for tau in (.01,.02,.05,.10,.25,.50,.75,1.):
        summarize(base, fixed, earliest(fixed, tau), "fixed", 0)
    for tau in (.25,.5,.75,1.25,1.5,2.,3.,4.,5.,6.,8.,10.,12.,15.):
        sample(base, "near", x, tau)
    sample(base, "far", x, order=by_r(x)[::-1])
    sample(base, "all", raw)
    sample(base, "epoch2016", cns5.coordinates(a, epoch=2016)*PC)
    dump(out, "skies", base)
    for rep in range(REPS):
        def generator(k):
            return np.random.default_rng([SEED, rep, k])
        sample(controls, "random_order", x, rep=rep, order=generator(1).permutation(len(x)))
        z = generator(2).normal(size=x.shape)
        z *= np.linalg.norm(x, axis=1, keepdims=True)/np.linalg.norm(z, axis=1, keepdims=True)
        sample(controls, "isotropic", z, rep=rep)
        rng = generator(3)
        plx = rng.normal(a[:,6], a[:,7])
        while (plx<=0).any():
            bad = plx<=0
            plx[bad] = rng.normal(a[bad,6], a[bad,7])
        sample(controls, "perturb", cns5.coordinates(a, plx=plx)*PC, rep=rep)
        idx = generator(4).permutation(len(fixed))
        for frac in (2,4,8,16,32,64):
            sub = fixed[idx[:len(fixed)//frac]]
            summarize(controls, sub, earliest(sub, 1.), f"one_of_{frac}", rep)
    dump(out, "controls", controls)


def run(out, catalogue):
    out.mkdir(parents=True, exist_ok=True)
    line(out)
    if catalogue is not None:
        analyze(catalogue.read_bytes(), out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUT)
    p.add_argument("--catalogue", type=Path, help="Verified local catalogue for all sky tables.")
    args = p.parse_args()
    run(args.out, args.catalogue)
