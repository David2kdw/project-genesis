"""Run design A. The simulation verifies an analytic statement, not vice versa."""
from __future__ import annotations

import math
from dataclasses import asdict
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm

from genesis.chain import Chain
from genesis.fate import FirstPassage, uniformized
from genesis.randomness import stream
from genesis.selection import ClosureFamily, classification_bound, equal_rates, selected_mixture

from .common import read, stats, table


def _flux(f: FirstPassage, t: float, source: str, moment: int) -> float:
    c = f.chain
    j = c.index[source]
    intensity = sum(e.rate for e in c.outgoing[source] if e.target in f.target)
    if not intensity:
        return 0.
    return quad(lambda x: x**moment*expm(c.Q*x)[c.index[c.start], j]*intensity,
                0, t, epsabs=1e-13)[0]


def _mean_se(x):
    if len(x) < 2:
        raise ArithmeticError("too few successful histories")
    return x.mean(), x.std(ddof=1)/np.sqrt(len(x))


def graph(cfg, base, out):
    t, seed = cfg["deadline"], cfg["seed"]
    density, estimates, routes, mix, curves, exact = [], [], [], [], [], []
    ref = base.passage(t)
    channels = base.chain
    scale = cfg["scale_control"]
    control = channels.scale({e.cause: scale for e in channels.edges})
    models = [(f"odds_{k:g}", base.tilt(k), k) for k in cfg["odds"]]
    models.append(("clock_control", control, None))
    reference_fraction = base.by(t)/base.eventual()
    for label, c, k in models:
        f = FirstPassage(c, base.target)
        p = f.passage(t)
        for age in cfg["cdf_times"]:
            a = f.by(age)
            curves.append(dict(model=label, time=age, hit=a, given_eventual=a/p.eventual,
                               base_given_eventual=base.by(age)/base.eventual()))
        probs = [_flux(f, t, s, 0) for s in c.states]
        joint_moment = sum(_flux(f, t, s, 1) for s in c.states)
        if not (math.isclose(sum(probs), p.by_deadline, abs_tol=1e-10)
                and math.isclose(joint_moment/p.by_deadline, p.mean_if_hit, abs_tol=1e-9)):
            raise ArithmeticError("first-passage moment and flux integrals disagree")
        if k is not None:
            expected = k*ref.eventual/(1-ref.eventual+k*ref.eventual)
            if abs(expected-p.eventual) > 1e-10 or abs(ref.mean_if_hit-p.mean_if_hit) > 1e-10:
                raise ArithmeticError("conditional or odds identity failed")
        exact.append(dict(model=label, **asdict(p), given_eventual=p.by_deadline/p.eventual,
                          difference_from_base=p.by_deadline/p.eventual-reference_fraction,
                          integration_error=abs(joint_moment/p.by_deadline-p.mean_if_hit)))
        posterior = selected_mixture(f, cfg["mixture"], t)
        for start, w in posterior.items():
            mix.append(dict(model=label, start=start, initial=cfg["mixture"][start],
                            among_timely_hits=w, probability=f.by(t, start)))
        for which, sample_f, n in [
            ("all", f, cfg["unconditional_worlds"]),
            ("eventual", FirstPassage(f.conditioned(), f.target), cfg["conditional_worlds"])
        ]:
            raw = uniformized(sample_f, t, n, stream(seed, "history", label, which))
            hit = np.isfinite(raw.hit_time)
            x = raw.hit_time[hit]
            pred = raw.predecessor[hit]
            mean, se = _mean_se(x)
            truth = p.by_deadline if which == "all" else p.by_deadline/p.eventual
            pse = math.sqrt(truth*(1-truth)/n)
            estimates.append(dict(model=label, sample=which, n=n, hits=len(x),
                                  exact=truth, estimate=len(x)/n, prob_mcse=pse,
                                  prob_z=(len(x)/n-truth)/pse, exact_conditional_mean=p.mean_if_hit,
                                  estimate_conditional_mean=mean, mean_mcse=se, mean_z=(mean-p.mean_if_hit)/se))
            for j, prob in enumerate(probs):
                if prob > 0:
                    routes.append(dict(model=label, sample=which, source=c.states[j],
                                       hits=len(x), count=(pred == j).sum(),
                                       empirical=(pred == j).mean(), exact=prob/p.by_deadline))
        # Explicit paths use direct jumps, independently of batched uniformization.
        rng = stream(seed, "history", "raw", label)
        diffs = {s: [] for s in c.states}
        for _ in range(cfg["density_paths"]):
            path = channels.sample(t, rng)
            diffs[path.last].append(c.log_density(path)-channels.log_density(path))
        for s, values in diffs.items():
            if not values:
                continue
            err = theory = None
            if k is not None:
                theory = math.log((1+(k-1)*base.eventual(s))/(1+(k-1)*base.eventual()))
                err = max(abs(x-theory) for x in values)
                if err > 1e-10:
                    raise ArithmeticError("path density ratio did not telescope")
            density.append(dict(model=label, endpoint=s, paths=len(values),
                                low=min(values), high=max(values), theory=theory, max_error=err))

    for name, rows in [("passage", exact), ("simulation", estimates), ("routes", routes),
                       ("mixture", mix), ("cdf", curves), ("likelihood", density)]:
        table(out / f"{name}.csv", rows)


def chronology(cfg, out):
    rows, gaps = [], []
    for n in cfg["serial_steps"]:
        for z in cfg["serial_rate_window"]:
            h = equal_rates(n, z)
            rows.append(dict(n=n, rate_window=z, **asdict(h), mean_uniform=n/(n+1),
                             one_accuracy=.5*(1+h.total_variation),
                             max_accuracy_100=classification_bound(h.kl, 100)))
        rng = stream(cfg["seed"], "gaps", str(n))
        m = cfg["spacing_worlds"]
        times = np.sort(rng.uniform(size=(m, n)), axis=1)
        intervals = np.diff(times, axis=1, prepend=0., append=1.)
        first = intervals[:, 0]
        half = .5/(n+1)
        gaps.append(dict(n=n, worlds=m, mean_last=times[:, -1].mean(),
                         cv_first=first.std(ddof=1)/first.mean(), cv_exact=math.sqrt(n/(n+2)),
                         min_below_half_mean=(intervals.min(axis=1) < half).mean(),
                         min_below_half_exact=1-.5**n,
                         largest_gap_median=np.median(intervals.max(axis=1))))
    table(out / "serial.csv", rows)
    table(out / "gaps.csv", gaps)


def closure(cfg, base, out):
    fam = ClosureFamily(base, "closed")
    t = cfg["deadline"]
    moments, sampling = [], []
    law = fam.tick_law()
    ht = FirstPassage(fam.K, fam.target).by(t)
    for d in cfg["closure_rates"]:
        m = fam.moments(d)[fam.i]
        original = fam.restore(d)
        f = FirstPassage(original, fam.target)
        discrepancy = np.abs(f.conditioned().Q - fam.K.Q).max()
        if discrepancy > 1e-10 or abs(f.eventual()-1/m) > 1e-10:
            raise ArithmeticError("common closure inversion failed")
        # Conditional on hit by t, there is an omitted tail in the inverse moment.
        no_closure = FirstPassage(original.scale({"window ends": 0}) if d else original,
                                  fam.target)
        hit_free = no_closure.by(t)
        moments.append(dict(closure=d, alpha=fam.alpha, eventual=f.eventual(), by_deadline=f.by(t),
                            by_given_eventual=f.by(t)/f.eventual(), exponential_moment=m,
                            finite_weight_variance=2*d < fam.alpha,
                            raw_inverse_if_truncated=f.by(t)/hit_free, free_by_deadline=hit_free,
                            max_rate_error=discrepancy, mixture_residual=law[-1]))
        if abs(f.by(t)/f.eventual()-ht) > 1e-10:
            raise ArithmeticError("conditional CDF changed")

    # All d scenarios share the same successful time distribution. Couple them
    # by using the very same dataset for each d and estimator within a size.
    for n in cfg["sample_sizes"]:
        replicates = cfg["repeated_datasets"]
        rng = stream(cfg["seed"], "inverse", str(n))
        measurements = {d: [] for d in cfg["repeated_rates"]}
        for i in range(0, replicates, 32):
            tau = fam.times(rng, (min(32, replicates-i), n), law)
            means = tau.mean(axis=1)
            for d, parts in measurements.items():
                strong, valid = fam.fit_time_scale(means, d)
                parts.append(np.column_stack((1/np.exp(d*tau).mean(axis=1),
                                               strong, np.clip(1-d*means, 0., 1.), ~valid)))
        for d, parts in measurements.items():
            x = np.vstack(parts)
            p = 1./fam.moments(d)[fam.i]
            for col, method in enumerate(["empirical_inverse", "known_shape", "exponential_shape"]):
                val = x[:, col]
                sampling.append(dict(closure=d, n=n, repetitions=replicates, method=method, truth=p,
                                     **stats(val), bias=val.mean()-p,
                                     rmse=np.mean((val-p)**2)**.5,
                                     fraction_boundary=(val==0).mean()))
    table(out / "closure.csv", moments)
    table(out / "inverse.csv", sampling)


def main():
    cfg = read("configs/history.json")
    c = Chain.load("configs/world.json")
    f = FirstPassage(c, c.marks[cfg["mark"]])
    out = Path("results/history")
    graph(cfg, f, out)
    chronology(cfg, out)
    closure(cfg, f, out)


if __name__ == "__main__":
    main()
