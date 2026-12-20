"""C5b. Do currently empty families still have a successful continuation?"""
from __future__ import annotations

import argparse
from collections import Counter,defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import t

from genesis.arrival import Forward
from genesis.audit import audit
from genesis.continuity import classify
from genesis.space import simulate_config
from .common import read,stats,table
from .disk import _cache,SOURCE

OUT = Path("results/continuity")
PRIMARY = ("active_sites","active","A_all","V_all","A_seen","A_weighted","V_weighted")
TIMES = (100000,150000,200000)
SPEEDS = {"normal":.02,"slow":.005,"fast":.08}
RULES = {"reuse":2000,"once":260000}
SEEDS = range(15101000,15101016)


def tally(families):
    n = len(families)
    count = Counter(f.status for f in families)
    seen = [f for f in families if f.visible]
    nvis = sum(f.visible for f in seen)
    row = dict(founders=n,attributed=len(seen),visible=nvis,
               active_sites=sum(f.active for f in families),
               **{k:count[k] for k in ("active","return","failed","ended")},
               pending=sum(f.pending for f in families),starts=sum(f.started for f in families))
    for label in ("A","V"):
        def yes(f):
            return int(f.active>0 if label=="A" else f.viable)
        total = sum(map(yes,families))/n if n else ""
        cond = sum(map(yes,seen))/len(seen) if seen else ""
        weighted = sum(f.visible*yes(f) for f in seen)/nvis if nvis else ""
        row.update({label+"_all":total,label+"_seen":cond,label+"_weighted":weighted,
                    label+"_selection":cond-total if seen else "",
                    label+"_size":weighted-cond if seen else ""})
    return row


def encounters(h,time):
    counts = Counter()
    for a in h.attempts:
        if a.kind!="relay" or a.depart>time:
            continue
        if a.arrival is None:
            counts["unreachable"]+=1
        elif a.arrival<=time:
            if a.outcome=="accepted":
                counts["accepted"] += 1
                if h.episodes[a.child].ordinal>0:
                    counts["renewed"] += 1
            else:
                same = h.episodes[a.blocked_by].root==h.episodes[a.parent].root
                counts[a.outcome+("_own" if same else "_other")] += 1
    return dict(max_depth=max((e.depth for e in h.episodes if e.start<=time),default=0),
                locations=len({e.site for e in h.episodes if e.start<=time}),
                **{k:counts[k] for k in ("unreachable","accepted","renewed","busy_own",
                                         "busy_other","refractory_own","refractory_other")})


def run(job):
    cache,seed,rule,speed = job
    path = cache/f"{seed}_{rule}_{speed}.json"
    if path.exists():
        return read(path)
    cfg = read(SOURCE)
    cfg["dynamics"].update(refractory=RULES[rule],speed=SPEEDS[speed],horizon=260000)
    h = simulate_config(cfg,seed)
    checked = audit(h)
    x = [(a.target,a.depart) for a in h.attempts if a.kind=="origin"]
    exogenous = hashlib.sha256(json.dumps(x).encode()).hexdigest()
    base = dict(seed=seed,rule=rule,speed=speed)
    info = dict(**base,exogenous=exogenous,**checked)
    views = Forward(h,cfg["observer"])
    summaries,ages = [],[]
    for time in TIMES:
        shot = views.snapshot(time)
        if shot.values!=h.snapshot(time,cfg["observer"]):
            raise ArithmeticError("observation mismatch")
        families = classify(h,shot)
        cell = tally(families)
        if (cell["active_sites"]!=len(shot.active) or cell["visible"]!=len(shot.visible)
           or cell["A_weighted"]!=shot.partition(h)["ongoing_share"]):
            raise ArithmeticError("family count mismatch")
        check = encounters(h,time)
        if rule=="once" and check["locations"]!=cell["starts"]:
            raise ArithmeticError("site reused despite exclusion")
        summaries.append(dict(**base,time=time,**cell,**check))
        if time==TIMES[-1]:
            for lo in range(0,time,20000):
                records = [f for f in families if lo<=f.age<lo+20000]
                ages.append(dict(**base,time=time,age_from=lo,**tally(records)))
            if sum(r["founders"] for r in ages)!=len(families):
                raise ArithmeticError("age bins do not add up")
    ans = dict(check=info,summaries=summaries,ages=ages)
    tmp = path.with_suffix(".partial")
    tmp.write_text(json.dumps(ans,allow_nan=False),encoding="utf8")
    tmp.replace(path)
    return ans


def summary():
    with (OUT/"runs.csv").open(encoding="utf8") as f:
        rows = list(csv.DictReader(f))
    data = {(r["rule"],r["speed"],int(r["time"]),int(r["seed"])):r for r in rows}
    def vector(rule,speed,year,key):
        return np.array([float(data[rule,speed,year,j][key]) for j in SEEDS])
    metrics = list(rows[0])[4:]
    means = []
    for year in TIMES:
        for rule in RULES:
            for speed in SPEEDS:
                for metric in metrics:
                    x = vector(rule,speed,year,metric)
                    means.append(dict(time=year,rule=rule,speed=speed,metric=metric,**stats(x)))
    table(OUT/"summary.csv",means)
    contrasts = []
    ntests = len(PRIMARY)*2*3
    for s in ("fast","slow"):
        for key in PRIMARY:
            d = {r:vector(r,s,TIMES[-1],key)-vector(r,"normal",TIMES[-1],key) for r in RULES}
            d["interaction"] = d["once"]-d["reuse"]
            for mode,ds in d.items():
                info = stats(ds)
                width = t.ppf(1-.05/(2*ntests),len(ds)-1)*info["mcse"]
                contrasts.append(dict(rule=mode,speed=s,metric=key,n=len(ds),**info,
                                      lo=info["mean"]-width,hi=info["mean"]+width))
    table(OUT/"contrasts.csv",contrasts)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--summarize",action="store_true")
    args = parser.parse_args()
    if not args.summarize:
        cache = _cache()/"continuity"/hashlib.sha256(Path(__file__).read_bytes()).hexdigest()[:12]
        cache.mkdir(parents=True,exist_ok=True)
        jobs = [(cache,j,r,s) for j in SEEDS for s in SPEEDS for r in RULES]
        original = defaultdict(set)
        info,rows,ages = [],[],[]
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for i,data in enumerate(pool.map(run,jobs)):
                check = data["check"]
                info.append(check)
                original[check["seed"]].add(check["exogenous"])
                rows.extend(data["summaries"])
                ages.extend(data["ages"])
                print(i+1,len(jobs),check["seed"],check["rule"],check["speed"],
                      check["episodes"],flush=True)
        if not all(len(q)==1 for q in original.values()):
            raise ValueError("unmatched spontaneous proposals")
        table(OUT/"audit.csv",info)
        table(OUT/"runs.csv",rows)
        table(OUT/"ages.csv",ages)
    summary()
