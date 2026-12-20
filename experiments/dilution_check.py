"""After C4c. Fresh independent paired simulation of the s=3 range contrast."""
import csv

import numpy as np

from genesis.dilution import Chain
from .common import stats,table
from .dilution_paths import OUT
from .reach import Graph,Reach,compile_library


def main():
    seed,n = 14209003,16384
    rng = np.random.default_rng(seed)
    lib = Reach(compile_library())
    chain = Chain(3)
    graph = Graph.from_positions(chain.positions(),[1.,1.+chain.epsilon])
    m = chain.dimensions[-1]
    truth = [chain.contracted(p) for p in ("short","long")]
    lower = float(truth[1]["lower"])-float(truth[0]["upper"])
    upper = float(truth[1]["upper"])-float(truth[0]["lower"])
    trial = np.empty((n,2),dtype=np.int32)
    for i in range(n):
        trial[i] = lib.solve(graph,rng.exponential(size=len(graph.dest)),[m])[:,0]
    np.savez_compressed(OUT/"check_counts.npz",pairs=trial,seed=seed)
    with (OUT/"graphs.csv").open(newline="") as f:
        records = [r for r in csv.DictReader(f) if int(r["scale"])==3]
    initial = np.array([[int(r["pairs"]) for r in records if r["policy"]==p]
                        for p in ("short","long")]).T
    rows = []
    for name,d in (("initial",initial),("replication",trial)):
        x = d/chain.size**2
        delta = stats(x[:,1]-x[:,0])
        ref = np.clip(delta["mean"],lower,upper)
        row = dict(batch=name,n=len(x),seed=14200003 if name=="initial" else seed,
                   short=x[:,0].mean(),long=x[:,1].mean(),covariance=np.cov(x.T)[0,1],
                   correlation=np.corrcoef(x.T)[0,1],**delta,lower=lower,upper=upper,
                   outside_se=(delta["mean"]-ref)/delta["mcse"])
        print(row)
        rows.append(row)
    table(OUT/"check.csv",rows)


if __name__=="__main__":
    main()
