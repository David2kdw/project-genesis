"""Score both historical and prospectively held-out independent offers."""
from collections import Counter,defaultdict
import csv

import numpy as np

from .assembly_score import clock,score
from .assembly_sample import load
from .crowd_panel import design,fields,OUT,HISTORY,METHODS
from .common import table


ENDPOINTS = (("large","hit"),("large","distinct"),("large","share_writer"),
             ("date","tilt"),("date","tilt_pairs"))


def rows(name):
    with (OUT/(name+".csv")).open(encoding="utf-8",newline="") as f:
        yield from csv.DictReader(f)


def compare(c,data,pred,curves,group):
    samples,timing,obs = [],[],[]
    stops = None
    ranks = {}
    for method in METHODS:
        key = c.name,method
        p = pred[key]
        meta = fields(c,method)
        sample,cut = score(c,data,p)
        if stops is None:
            stops = [row|dict(scope=meta["scope"]) for row in cut]
        row,cdf = clock(c,data,dict(p,establish=p["max_establish"]),curves[key],group)
        if not obs:
            obs = [dict(cell=c.name,scope=meta["scope"],time=x["time"],observed=x["observed"])
                   for x in cdf]
        timing.append(meta|row|dict(scope=meta["scope"]))
        ranks[method] = dict(clock=row["gap"])
        for x in sample:
            if (x["setting"],x["metric"]) in ENDPOINTS:
                ranks[method][x["metric"]] = abs(x["difference"])
        if len(ranks[method])!=1+len(ENDPOINTS):
            raise ArithmeticError("secondary endpoints missing")
        samples.extend([x|meta for x in sample])
    ranks_table = []
    for method,values in ranks.items():
        for metric,loss in values.items():
            losses = np.array([x[metric] for x in ranks.values()])
            ranks_table.append(dict(**fields(c,method),metric=metric,error=loss,
                                    best=int(loss==losses.min()),tied=int((losses==loss).sum()>1),
                                    rank=1+int((losses<loss).sum()),excess=loss-losses.min()))
    return samples,timing,obs,ranks_table,stops


def groups(ranks):
    sets = defaultdict(list)
    for r in ranks:
        scopes = [(r["scope"],"all")]
        if r["scope"]=="new":
            scopes.append(("new",r["power"]))
            if r["case"]!="reserve":
                scopes.append(("signal",r["power"]))
                scopes.append(("signal","all"))
        for name,power in scopes:
            sets[name,power,r["metric"],r["method"]].append(r)
    for (s,p,m,method),values in sets.items():
        err = [r["error"] for r in values]
        yield dict(scope=s,power=p,metric=m,method=method,cells=len(err),
                   mean=np.mean(err),median=np.median(err),max=max(err),
                   first=sum(r["best"] for r in values),
                   exclusive=sum(r["best"] and not r["tied"] for r in values),
                   mean_rank=np.mean([r["rank"] for r in values]))


def run():
    pred = {(r["cell"],r["method"]):r for r in rows("predictions")}
    curves = defaultdict(list)
    for r in rows("calendar"):
        curves[r["cell"],r["method"]].append(r)
    _,cells = design()
    counts = Counter(c.case==HISTORY for c in cells)
    result = []
    for c in cells:
        old = c.case==HISTORY
        data = load(c) if old else load(c,OUT)
        result.append(compare(c,data,pred,curves,counts[old]))
    for j,name in enumerate(("scores","timing","observed","ranks","stops")):
        data = [row for batch in result for row in batch[j]]
        table(OUT/(name+".csv"),data)
        if name=="ranks":
            table(OUT/"summary.csv",groups(data))


if __name__=="__main__":
    run()
