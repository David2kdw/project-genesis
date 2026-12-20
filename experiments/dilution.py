"""C4c. Bounded contraction, directed link samples and calendar comparisons."""
import csv
import itertools

import numpy as np

from genesis.dilution import Chain
from .common import stats,table
from .dilution_paths import OUT
from .reach import Graph,Reach,compile_library


def main():
    rows = []
    for s in (*range(2,17),32,64,100,1000,10000):
        for mode in ("short","long","preserve","ignore"):
            rows.append(Chain(s).contracted(mode))
    table(OUT/"certified.csv",rows)
    library = Reach(compile_library())
    runs = []
    for s,n in ((2,2048),(3,1024),(4,256)):
        g = Chain(s)
        scene = Graph.from_positions(g.positions(),[1.,1.+g.epsilon])
        m = g.dimensions[-1]
        seed = 14200000+s
        rng = np.random.default_rng(seed)
        for i in range(n):
            count = library.solve(scene,rng.exponential(size=len(scene.dest)),[m])[:,0]
            for j,name in enumerate(("short","long")):
                runs.append(dict(scale=s,policy=name,seed=seed,draw=i,pairs=count[j],
                                 fraction=count[j]/g.size**2))
    table(OUT/"graphs.csv",runs)
    with (OUT/"events.csv").open(newline="") as f:
        full = list(csv.DictReader(f))
    summary = []
    for s,name in itertools.product((2,3,4),("short","long")):
        bounds = Chain(s).contracted(name)
        for method,data in (("engine",full),("links",runs)):
            vals = [float(r["fraction"]) for r in data if int(r["scale"])==s and r["policy"]==name]
            if not vals:
                continue
            est = stats(vals)
            v = np.clip(est["mean"],float(bounds["lower"]),float(bounds["upper"]))
            z = (est["mean"]-v)/est["mcse"]
            row = dict(scale=s,policy=name,method=method,n=len(vals),**est,
                       lower=bounds["lower"],upper=bounds["upper"],outside_se=z)
            summary.append(row)
            print(s,name,method,est["mean"],est["mcse"],z,flush=True)
    table(OUT/"comparison.csv",summary)


if __name__=="__main__":
    main()
