"""F3c. Deterministic design and independent first-passage evaluation."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import replace, asdict
from math import erfc, sqrt, log
from itertools import product

import numpy as np

from .common import read, table
from .convention_counts import compile_kernel, histories
from .formation import OUT, CONFIG, entry_threshold
from .establish import wilson
from genesis.conventions import Convention, critical_local, Binary
from genesis.formation import entry_by, projected
from genesis.randomness import stream

CHANGES = [{}, {"same":.92}, {"same":.98}, {"setting":.58}, {"setting":.76},
           {"reset":.4}, {"reset":1.}, {"success":.91}, {"success":.99},
           {"change":.0003}, {"change":.01}, {"change":.02}]
POWERS = [12, 16, 20]
MEDIAN = .6744897501960817


def forecast(line):
    i, change = line
    cfg = read(CONFIG)
    r = replace(Convention(**cfg["rule"]), **change)
    name = next((f"{k}={v}" for k, v in change.items()), "reference")
    critical = critical_local(r)
    T = cfg["horizon"]
    def event(z):
        law = replace(r, local=critical*z)
        var = list(projected(law, 60))[-1][-1]
        candidate = MEDIAN*sqrt(var.sum()/(1<<16))
        if not 0 <= candidate <= 1:
            return -1
        return int(entry_by(Binary.given(law), [candidate], T)[0])
    grid = np.linspace(.01, .99999, 51)
    raw = np.array([event(x) for x in grid])
    hits = raw == 1
    valid = raw != -1
    switches = np.sum((hits[:-1] != hits[1:]) & valid[:-1] & valid[1:])
    up = np.flatnonzero(hits[1:] & (raw[:-1] == 0))+1
    if not hits.any():
        status = "none"
        chosen = grid[-1]
    elif not len(up):
        status = "no_valid_crossing"
        chosen = grid[hits.argmax()]
    else:
        status = "bracket"
        j = up[0]
        low, high = grid[j-1:j+1]
        for _ in range(30):
            mid = (low+high)/2
            outcome = event(mid)
            if outcome < 0:
                raise ArithmeticError("invalid projection inside a bracket")
            if outcome:
                high = mid
            else:
                low = mid
        chosen = (low+high)/2
    law = replace(r, local=float(critical*chosen))
    try:
        _, left, right = entry_threshold(law, .9, T)
        bias = .5*(left+right)
    except ArithmeticError:
        status = status+"_invalid"
        bias = 0.
    base = dict(index=i, name=name, status=status, switches=switches,
                invalid=int((~valid).sum()), coarse_pattern="".join("x01"[x+1] for x in raw),
                min_coarse_yes=grid[hits.argmax()] if hits.any() else "",
                critical=critical, selected=chosen, exact_local=repr(law.local),
                unit=law.unit, bias=bias, **asdict(law))
    rows = []
    for t, y, gain, cov, var in projected(law,120):
        if t not in cfg["projection"]:
            continue
        for power in POWERS:
            n = 1 << power
            def prob(v):
                return erfc(bias*sqrt(n/(2*v))) if bias else ""
            rows.append(dict(**base, projection=t, capacity=n,
                             total=prob(var.sum()), initial=prob(var[0]),
                             scale=sqrt(var.sum())))
    return rows


def run_one(row):
    cfg = read(CONFIG)
    index, cap, n = int(row["index"]), int(row["capacity"]), 4096
    rule = replace(Convention(**cfg["rule"]), **CHANGES[index],
                   local=float(row["exact_local"]))
    rng = stream(cfg["seed"], "transfer", str(index), str(cap))
    events, _ = histories(rng, rule, cap, n, cfg["horizon"], cfg["thresholds"])
    hit = int((events[:, 2]>0).sum())
    fail = int((events[:, 4]>0).sum())
    low, high = wilson(hit, n)
    delta = sqrt(log(2*len(CHANGES)*len(POWERS)/.05)/(2*n))
    fair = row["status"] == "bracket"
    pred = float(row["total"]) if fair else ""
    error = hit/n-pred if fair else ""
    return dict(index=index, name=row["name"], local=rule.local, capacity=cap,
                n=n, entries=hit, prior_empty=fail, undecided=n-hit-fail,
                observed=hit/n, prediction=pred, lo=low, hi=high,
                lower=max(0.,hit/n-delta), upper=min(1.,hit/n+delta),
                error=error, absolute=abs(error) if fair else "")


def score(rows, results):
    indices = [i for i in range(len(CHANGES)) if results[i, 65536]["prediction"] != ""]
    for test in ("transfer", "reference"):
        group = [i for i in indices if (i != 0) == (test=="transfer")]
        if not group:
            continue
        for power in [0, *POWERS]:
            for t in (15,30,60,90,120):
                cells = [v for v in rows if int(v["index"]) in group and int(v["projection"])==t
                         and (power == 0 or int(v["capacity"]) == 1<<power)]
                for key in ("total","initial"):
                    err = []
                    for c in cells:
                        y = results[int(c["index"]),int(c["capacity"])]["observed"]
                        err.append(abs(float(c[key])-y))
                    yield dict(group=test, k=1<<power if power else "all", t=t,
                               model=key, n=len(err), mean=np.mean(err), maximum=max(err),
                               over_05=sum(y>.05 for y in err), over_10=sum(y>.10 for y in err))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("design","test"))
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.stage == "test":
        compile_kernel()
    with ProcessPoolExecutor(args.workers) as pool:
        if args.stage == "design":
            plans = []
            for group in pool.map(forecast, enumerate(CHANGES)):
                p = next(x for x in group if x["projection"]==60 and x["capacity"]==65536)
                print(p["name"], p["status"], p["local"], p["total"], flush=True)
                plans.extend(group)
            table(OUT/"transfer_design.csv", plans)
        else:
            with (OUT/"transfer_design.csv").open(newline="", encoding="utf8") as f:
                plans = list(csv.DictReader(f))
            trials = list(pool.map(run_one, (r for r in plans if r["projection"]=="60")))
            table(OUT/"transfer.csv", trials)
            table(OUT/"transfer_scores.csv",
                  score(plans,{(r["index"],r["capacity"]):r for r in trials}))
