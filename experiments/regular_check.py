"""Larger, parallel replication of the one-step covariance audit."""
from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from math import sqrt

from .regular_audit import audit,GRAPHS,design,OUT,table


def part(job):
    cfg,g,i = job
    return list(audit(cfg,g,cfg["audit"]["K"],8192,33027581091,"repeat",str(i)))


def combine(group):
    item = group[0]
    n = sum(a["n"] for a in group)
    mean = sum(a["mean"]*a["n"] for a in group)/n
    ss = sum(a["mcse"]**2*a["n"]*(a["n"]-1)+a["n"]*(a["mean"]-mean)**2 for a in group)
    se = sqrt(ss/(n*(n-1)))
    return dict(item,n=n,mean=mean,mcse=se,standard=(mean-item["target"])/se)


def main(workers):
    cfg,_ = design()
    groups = defaultdict(list)
    with ProcessPoolExecutor(workers) as pool:
        for q in pool.map(part,[(cfg,g,i) for g in GRAPHS for i in range(16)]):
            for r in q:
                groups[r["graph"],r["method"],r["measure"]].append(r)
    table(OUT/"audit_repeat.csv",[combine(v) for v in groups.values()])


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    main(p.parse_args().workers)
