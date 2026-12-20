"""C5. Million-candidate histories with aligned spontaneous proposals."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import replace
import hashlib
import json
from pathlib import Path
import platform

import numpy as np
from scipy.stats import t

from genesis.arrival import Forward
from genesis.audit import audit
from genesis.space import Disk,Dynamics,bank,simulate
from .common import read,stats,table
from .disk_bench import OUT,SOURCE

NPAIRS = 24
CASES = ("moving","static","slow","fast","no_relay")
PRIMARY = ("active","visible","empty_share","same_share","ongoing_share","jaccard")
SCENES = ("offset","center","instant")
BASE = 15001000


def _cache():
    h = hashlib.sha256((platform.python_version()+np.__version__).encode())
    for f in (SOURCE,Path(__file__),*sorted(Path("genesis").glob("*.py"))):
        h.update(f.read_bytes())
    return Path(".build/disk")/h.hexdigest()[:16]


def compare(a,b):
    if not a and not b:
        return ""
    return len(a & b)/len(a | b)


def experiment(job):
    seed,cache = job
    outfile = cache/f"{seed}.json"
    if outfile.exists():
        return read(outfile)
    config = read(SOURCE)
    disk = Disk(**config["disk"])
    d = Dynamics.from_dict(config["dynamics"])
    profiles = bank(config["profiles"])
    totals,snapshots = [],[]
    ref = None
    positions = None
    for case in CASES:
        disk_rule = replace(disk,drift=0.) if case=="static" else disk
        if case=="no_relay":
            rule = replace(d,launch_rate=0.)
        elif case in ("slow","fast"):
            rule = replace(d,speed=.005 if case=="slow" else .08)
        else:
            rule = d
        sites = disk_rule.generate(seed)
        if positions is None:
            positions = sites.position
        elif not np.array_equal(positions,sites.position):
            raise ValueError("mismatched initial positions")
        h = simulate(sites,rule,profiles,seed)
        o = [(a.target,a.depart) for a in h.attempts if a.kind=="origin"]
        checked = audit(h)
        all_counts = h.totals()
        outcomes = all_counts.pop("outcomes")
        base = dict(seed=seed,case=case)
        reference_shot = None
        for scene in SCENES:
            origin = (0.,0.,0.) if scene=="center" else config["observer"]
            delayed = scene!="instant"
            fwd = Forward(h,origin,delay=delayed)
            for year in (config["times"] if scene=="offset" else (rule.horizon,)):
                frame = fwd.snapshot(year)
                if delayed and frame.values!=h.snapshot(year,origin):
                    raise ArithmeticError(f"arrival and lookback calculations disagree for {seed}")
                if scene=="offset" and year==rule.horizon:
                    reference_shot = frame
                parts = frame.partition(h)
                if (sum(parts[k] for k in ("empty","same","successor","other"))!=len(frame.visible)
                        or parts["empty"]!=frame.values["visible_but_empty"]):
                    raise ArithmeticError("inconsistent attribution")
                snapshots.append(dict(**base,scene=scene,**frame.values,**parts))
            del fwd
        current,visible = set(reference_shot.active),set(reference_shot.visible)
        if ref is None:
            ref = o,current,visible
        elif o!=ref[0]:
            raise ArithmeticError("unpaired source proposals")
        totals.append(dict(**base,**all_counts,origin_attempts=len(o),
                           **{k:outcomes.get(k,0) for k in ("busy","unreachable","refractory","flight")},
                           flights=checked["flights"],max_error=checked["max_distance_error"],
                           active_overlap=compare(current,ref[1]),visible_overlap=compare(visible,ref[2])))
        del h
    record = dict(totals=totals,snapshots=snapshots)
    tmp = outfile.with_suffix(".partial")
    tmp.write_text(json.dumps(record,allow_nan=False))
    tmp.replace(outfile)
    return record


def summary():
    cfg = read(SOURCE)
    with (OUT/"views.csv").open(encoding="utf8") as f:
        shots = list(csv.DictReader(f))
    horizon = cfg["dynamics"]["horizon"]
    def select(case,scene,year):
        m = {int(r["seed"]):r for r in shots
             if r["case"]==case and r["scene"]==scene and float(r["time"])==year}
        if sorted(m)!=list(range(BASE,BASE+NPAIRS)):
            raise ArithmeticError("missing histories")
        return m
    means,contrasts = [],[]
    for scene in SCENES:
        for year in (cfg["times"] if scene=="offset" else (horizon,)):
            ref = select(CASES[0],scene,year)
            for case in CASES:
                cell = select(case,scene,year)
                for metric in (*PRIMARY,"attributed_roots","active_roots","common_roots",
                               "past_active","emitting","received","relics","visible_but_empty",
                               "received_after_end","same","successor","other","ongoing"):
                    data = [float(cell[j][metric]) for j in cell if cell[j][metric]!=""]
                    if len(data)>1:
                        means.append(dict(scene=scene,time=year,case=case,metric=metric,n=len(data),
                                          **stats(data)))
                    if scene!="offset" or year!=horizon or case==CASES[0] or metric not in PRIMARY:
                        continue
                    delta = [float(cell[j][metric])-float(ref[j][metric]) for j in cell
                             if cell[j][metric]!="" and ref[j][metric]!=""]
                    q = stats(delta)
                    family = (len(CASES)-1)*len(PRIMARY)
                    half = t.ppf(1-.05/(2*family),len(delta)-1)*q["mcse"]
                    contrasts.append(dict(case=case,metric=metric,n=len(delta),**q,
                                          lower=q["mean"]-half,upper=q["mean"]+half))
    table(OUT/"summary.csv",means)
    table(OUT/"contrasts.csv",contrasts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--summarize",action="store_true",help="only recompute summaries")
    args = parser.parse_args()
    if not args.summarize:
        cache = _cache()
        cache.mkdir(parents=True,exist_ok=True)
        jobs = [(seed,cache) for seed in range(BASE,BASE+NPAIRS)]
        totals,shots = [],[]
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for i,r in enumerate(pool.map(experiment,jobs)):
                totals.extend(r["totals"])
                shots.extend(r["snapshots"])
                print(i+1,NPAIRS,"seeds verified",flush=True)
        table(OUT/"ensemble.csv",totals)
        table(OUT/"views.csv",shots)
    summary()


if __name__=="__main__":
    main()
