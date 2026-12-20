"""H2. Retain a complete replay from the first block in each passive K=1024 cell."""
from __future__ import annotations

import numpy as np

from genesis.randomness import stream
from .audience import simulate
from .audience_plan import cases,OUT
from .audience_sample import ARMS,FIELDS,load
from .common import table


def replays():
    cfg,plans = cases()
    for c in plans:
        if c.K!=1024 or c.offset:
            continue
        for arm in ARMS:
            r = stream(cfg["seed"],"audience",c.name(),arm,"0")
            m = c.model
            a = m if arm=="alt" else m.as_neutral()
            x = c.start()
            d,z = simulate(r,a,c.K,1,range(1,c.checks[-1]+1),current=x,previous=x,observer=m)
            ref = load(c,arm)
            for k in FIELDS:
                if not np.array_equal(d[k][0,np.array(c.checks)-1],ref[k][0]):
                    raise ArithmeticError("draw not reproduced")
            for j,counts in enumerate(z[0]):
                labels = {f"n{i+1}":int(counts[i]) if i<m.k else None for i in range(4)}
                yield dict(case=c.name(),arm=arm,**{k:v[0,j] for k,v in d.items()},**labels)


if __name__=="__main__":
    table(OUT/"traces.csv",replays())
