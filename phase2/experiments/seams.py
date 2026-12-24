"""Learning to ask a question under the sheets. See journal 28 and notes 21–22."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, replace
from itertools import groupby
from math import sqrt
from pathlib import Path

import numpy as np

from ..models import seams as m
from ..models.seam_exam import exam
from .tables import dump

OUT = Path(__file__).resolve().parents[1] / "results" / "seams"
SEED = 2026122401
RUNS = 128
N = 16
FEE = 3
ROUNDS = 512
CHECKS = (32, 96, 160, 256, 384, 416, 480)
BODIES = ("B", "E", "R", "L", "ER", "EL", "RL", "ERL")
PROFILES = ("plain", "early", "long", "late", "spaced", "even")


def price(profile, i):
    """Training cost in round i (0-based), per 16 points of full success."""
    if not 0 <= i < ROUNDS or profile not in PROFILES:
        raise ValueError("unknown price schedule or round")
    if profile == "even":
        return FEE * 13/16
    free = ((profile == "early" and i < 96) or (profile == "long" and i < 384)
            or (profile == "late" and i >= 416)
            or (profile == "spaced" and i % 16 in (0, 5, 11)))
    return 0 if free else FEE


@dataclass(frozen=True)
class Case:
    body: str
    profile: str = "plain"
    q: float = .5
    control: str = "none"

    @property
    def setting(self):
        return m.School(n=N, q=self.q, days=64, fee=FEE,
                        kind="yoked" if self.control == "yoked" else "seam",
                        allow=self.control != "shut", neutral=self.control == "neutral",
                        echo="E" in self.body, relative="R" in self.body,
                        linked="L" in self.body)

    @property
    def name(self):
        return f"{self.body}.{self.profile}.{int(100*self.q)}.{self.control}"

    @property
    def trace(self):
        return self.body in ("E", "ERL") and self.q == .5 and self.control == "none"


def conditions():
    for body in BODIES:
        yield Case(body)
        yield Case(body, "early")
    for body in ("E", "ERL"):
        for q in (0, .25, .75, 1):
            yield Case(body, q=q)
        for control in ("yoked", "neutral", "shut"):
            yield Case(body, control=control)
        for profile in PROFILES[2:]:
            yield Case(body, profile)


def select(case, run, trace):
    """Return one winner per history. No counterfactuals used during selection."""
    rng = np.random.default_rng([SEED, run])
    s = case.setting
    pop = m.blank(s.parents)
    snapshots = []
    last = 0
    for end in (CHECKS if trace else ()) + (ROUNDS,):
        costs = (price(case.profile, i) for i in range(last, end))
        for fee, segment in groupby(costs):
            pop = m.season(rng, pop, replace(s, fee=fee), sum(1 for _ in segment))
        last = end
        if end < ROUNDS:
            side = np.random.default_rng([SEED, run, 1, end])
            snapshots.append((end, m.representative(side, pop, s)))
    return m.representative(rng, pop, s), snapshots


def held_out(run, setting, w):
    # Use exactly the same fresh trials for the home and reference tasks
    # except for the stated differences in visibility and signal source.
    rng = np.random.default_rng([SEED, run, 2])
    sea = m.boards(rng, 4096, setting.n, setting.q, setting.kind)
    actions = m.choose(w[None, :], sea.codes(), echo=setting.echo)
    values = m.check(actions, sea.posterior(), fee=FEE)
    return {key: x.mean() for key, x in values.items()}


def certify(scores, s):
    """Fail closed on any discrepancy with note 22."""
    err = scores["clear_e"]
    if not s.echo:
        if (scores["two_ask"] > min(1, 2*err)+1e-10 or
                scores["two_net"] > .5+(.5-FEE/16)*min(1, 2*err)+1e-10 or
                err*(FEE/16) > 1-scores["clear_net"]+1e-10):
            raise ArithmeticError("local bound")
    proof = (err == 0 and scores["blur_gain"] > 1e-10)
    if proof and s.echo and s.linked and s.relative:
        if abs(scores["interior_net"] - (1-FEE/16)) > 1e-10:
            raise ArithmeticError("interior guarantee")
    return dict(evidence=int(proof),
                both=int(scores["clear_net"] > .90 and scores["two_net"] > .72))


def identify(case, run):
    return dict(case=case.name, run=run)


def one(arg):
    case, run = arg
    s = case.setting
    w, snapshots = select(case, run, case.trace)
    first = identify(case, run)
    exact = exam(w, N, s.echo)
    no_echo = exam(w, N, False)
    certify(no_echo, replace(s, echo=False))
    home = held_out(run, s, w)
    sea = (home if s.kind == "seam" and s.q == .5 else
           held_out(run, replace(s, q=.5, kind="seam"), w))
    scores = {**exact, **certify(exact, s)}
    for key in ("clear_net", "blur_net", "two_ask", "two_net", "interior_net"):
        scores["mute_"+key] = no_echo[key]
    for prefix, row in [("home", home), ("sea", sea)]:
        for key, value in row.items():
            if key != "untested":
                scores[f"{prefix}_{key}"] = value
    trace = []
    for end, old in snapshots:
        mid = exam(old, N, s.echo)
        trace.append(dict(**first, rounds=end, **mid, **certify(mid, s)))
    params = dict(first, **{f"w{i}": v for i, v in enumerate(w)})
    return first, params, scores, trace


def contrast(data):
    """Across-run paired differences, including the interaction on the same seeds."""
    rows = []

    def record(label, weights):
        inputs = [data[case.name] for _, case in weights]
        for key in inputs[0][0]:
            diff = sum(weight*np.array([s[key] for s in block], float)
                       for (weight, _), block in zip(weights, inputs, strict=True))
            sd = diff.std(ddof=1)
            rows.append(dict(pair=label, measure=key, runs=len(diff),
                             mean=diff.mean(), sd=sd, se=sd/sqrt(len(diff)),
                             positive=int((diff > 1e-10).sum()),
                             negative=int((diff < -1e-10).sum())))

    for profile in ("plain", "early"):
        for body in ("E", "ER", "EL", "RL"):
            record(f"ERL-{body}.{profile}",
                   [(1, Case("ERL", profile)), (-1, Case(body, profile))])
    effects = {}
    for body in ("E", "ERL"):
        base = Case(body)
        effects[body] = [(1, Case(body, "early")), (-1, base)]
        record(f"{body}.early-plain", effects[body])
        for ctrl in ("yoked", "neutral", "shut"):
            record(f"{body}.plain-{ctrl}", [(1, base), (-1, Case(body, control=ctrl))])
        for profile in PROFILES[2:]:
            record(f"{body}.early-{profile}",
                   [(1, Case(body, "early")), (-1, Case(body, profile))])
    record("interaction", effects["ERL"] + [(-a, case) for a, case in effects["E"]])
    return rows


def generate(out, workers=1, runs=RUNS):
    if runs < 2:
        raise ValueError("at least two runs for paired variability")
    out.mkdir(parents=True, exist_ok=True)
    genotypes, samples, groups, trace = [], [], [], []
    all_data = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for case in conditions():
            jobs = [(case, run) for run in range(runs)]
            rows = []
            for first, params, scores, checkpoints in pool.map(one, jobs):
                genotypes.append(params)
                samples.append({**first, **scores})
                trace.extend(checkpoints)
                rows.append(scores)
            all_data[case.name] = rows
            for key in rows[0]:
                values = np.array([r[key] for r in rows])
                sd = values.std(ddof=1)
                groups.append(dict(case=case.name, measure=key, runs=runs,
                                   mean=values.mean(), sd=sd, se=sd/sqrt(runs)))
            print("completed", case.name, flush=True)
    dump(out, "weights", genotypes)
    dump(out, "sample", samples)
    dump(out, "groups", groups)
    dump(out, "contrasts", contrast(all_data))
    dump(out, "checkpoints", trace)
    dump(out, "oracle", [dict(n=N, q=q, fee=FEE, passive=o["passive"],
                               ask=o["ask"], gain=o["gain"], net=o["passive"]+o["gain"])
                         for q in np.linspace(0, 1, 101) for o in [m.oracle(N, q, FEE)]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--runs", type=int, default=RUNS)
    args = parser.parse_args()
    generate(args.out, args.workers, args.runs)
