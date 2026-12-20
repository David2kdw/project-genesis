"""C5d. Separate a causal change in the model from how random draws are paired."""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import t

from genesis.arrival import Forward
from genesis.audit import audit
from genesis.geometry import Disk,Navigation
from genesis.space import Dynamics,bank,simulate
from .common import read,stats,table
from .disk import SOURCE,_cache,compare


OUT = Path("results/pairing")
SEEDS = range(15201000,15201016)
ARMS = ("static","moving","id_static","id_moving","reverse_static")


def shared(a,b):
    """Probability a common continuous uniform selects the same item."""
    left,right = (tuple(q) or (-1,) for q in (a,b))
    n,m = len(left),len(right)
    rank = {k:j for j,k in enumerate(right)}
    match = 0
    for i,k in enumerate(left):
        if k not in rank:
            continue
        j = rank[k]
        match += max(0,min((i+1)*m,(j+1)*n)-max(i*m,j*n))
    return match/(n*m)


def matches(a,b):
    left,right = set(a or (-1,)),set(b or (-1,))
    return dict(both_open=int(bool(a) and bool(b)),both_empty=int(not a and not b),
                same_set=int(left==right),same_order=int(a==b),
                rank=shared(a,b),site_id=shared(sorted(a),sorted(b)),
                reverse=shared(a,a[::-1]),
                maximum=len(left & right)/max(len(left),len(right)))


class Reordered(Navigation):
    """Apply an outcome-neutral permutation *after* selecting candidates."""

    def __init__(self,sites,d,arm,alternate=None):
        super().__init__(sites,d.speed,d.reach,d.neighbors)
        self.arm = arm
        self.alternate = alternate
        self.diagnostic = Counter()

    def routes(self,source,depart):
        targets,dt = super().routes(source,depart)
        if self.alternate is not None:
            other,_ = self.alternate.routes(source,depart)
            self.diagnostic.update(matches(targets.tolist(),other.tolist()))
        if self.arm.startswith("id_"):
            perm = np.argsort(targets)
            return targets[perm],dt[perm]
        if self.arm=="reverse_static":
            return targets[::-1],dt[::-1]
        return targets,dt


def run(job):
    cache,seed = job
    path = cache/f"{seed}.json"
    if path.exists():
        return read(path)
    cfg = read(SOURCE)
    disk = Disk(**cfg["disk"])
    d = Dynamics.from_dict(cfg["dynamics"])
    moving = disk.generate(seed)
    static = replace(disk,drift=0.).generate(seed)
    if not np.array_equal(static.position,moving.position):
        raise ValueError("geometry mismatch")
    alternate = Navigation(moving,d.speed,d.reach,d.neighbors)
    labels = {}
    sizes = []
    totals = None
    clock = None
    for arm in ARMS:
        sites = moving if arm.endswith("moving") else static
        nav = Reordered(sites,d,arm,alternate if arm=="static" else None)
        h = simulate(sites,d,bank(cfg["profiles"]),seed,navigation=nav)
        checked = audit(h)
        roots = [(a.depart,a.target) for a in h.attempts if a.kind=="origin"]
        if clock is None:
            clock = roots
        elif roots!=clock:
            raise ArithmeticError("proposal mismatch")
        f = Forward(h,cfg["observer"]).snapshot(d.horizon)
        if f.values!=h.snapshot(d.horizon,cfg["observer"]):
            raise ArithmeticError("observer mismatch")
        labels[arm] = dict(active=set(f.active),visible=set(f.visible))
        n = sum(a.kind=="relay" for a in h.attempts)
        sizes.append(dict(seed=seed,arm=arm,origins=len(clock),relays=n,
                          active=len(f.active),visible=len(f.visible),**checked))
        if arm=="static":
            totals = dict(seed=seed,relays=n,**{k:v/n for k,v in nav.diagnostic.items()})
        del h,nav,f
    pairs = []
    for name,left,right in (("rank","static","moving"),("site_id","id_static","id_moving"),
                            ("reverse","static","reverse_static")):
        pairs.append(dict(seed=seed,coupling=name,
                          **{key:compare(labels[left][key],labels[right][key])
                             for key in ("active","visible")}))
    result = dict(sizes=sizes,matches=totals,pairs=pairs)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(result,allow_nan=False),encoding="utf8")
    tmp.replace(path)
    return result


def summarize():
    import csv
    with (OUT/"pairs.csv").open(encoding="utf8") as f:
        rows = {(int(r["seed"]),r["coupling"]):r for r in csv.DictReader(f)}
    out = []
    for mode in ("site_id","reverse"):
        for metric in ("active","visible"):
            x = [float(rows[j,mode][metric])-float(rows[j,"rank"][metric]) for j in SEEDS]
            summary = stats(x)
            half = t.ppf(1-.05/(2*4),len(x)-1)*summary["mcse"]
            out.append(dict(coupling=mode,metric=metric,n=len(x),**summary,
                            lower=summary["mean"]-half,upper=summary["mean"]+half))
    table(OUT/"contrasts.csv",out)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--summarize",action="store_true")
    args = parser.parse_args()
    if not args.summarize:
        cache = _cache()/"pairing"/hashlib.sha256(Path(__file__).read_bytes()).hexdigest()[:12]
        cache.mkdir(parents=True,exist_ok=True)
        sizes,route,pair = [],[],[]
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for i,data in enumerate(pool.map(run,[(cache,s) for s in SEEDS])):
                print(i+1,len(SEEDS),"paired",flush=True)
                sizes.extend(data["sizes"])
                route.append(data["matches"])
                pair.extend(data["pairs"])
        table(OUT/"runs.csv",sizes)
        table(OUT/"matches.csv",route)
        table(OUT/"pairs.csv",pair)
    summarize()
