"""B3a, exact survival of monomorphic worlds from an empty initial register."""
from __future__ import annotations

from itertools import product
from pathlib import Path

import numpy as np

from genesis.finite import CountChain
from genesis.records import Register,Rule

from .common import read,table


def run(cfg: dict, out: Path):
    all_rows, top = [], []
    T = cfg["horizons"]
    for write, switches in cfg["environments"].items():
        for q in switches:
            rule=Rule(**cfg["reference"], switch=q, write=write)
            reg=Register(rule)
            best, fixed, grid=reg.optima(cfg["points"])
            if len(fixed)!=1:
                raise ValueError("extend design for multiple equilibria")
            eq=fixed[0]
            policies=grid+[best,eq]
            for k in cfg["sizes"]:
                finite=CountChain(rule,k)
                counts=[1,k//2]
                pars=dict(write=write, switch=q, capacity=k)
                rows=[]
                err=0.
                for i, policy in enumerate(policies):
                    p, residual=finite.survival(policy.reliance,counts,T)
                    err=max(err,residual)
                    rows.append(p)
                    for j,n in enumerate(counts):
                        all_rows.append(dict(**pars, initial=n,
                            strategy=("grid" if i<len(grid) else ("growth" if i==len(grid) else "resident")),
                            reliance=policy.reliance, growth=policy.growth,
                            **{f"s{t}":p[j,z] for z,t in enumerate(T)}))
                trials=np.array(rows)
                for j,z in product(range(len(counts)),range(len(T))):
                    s=trials[:,j,z]
                    a=s.argmax()
                    good=s>=s[a]-1.e-8
                    top.append(dict(**pars,initial=counts[j], time=T[z],
                         x_resident=eq.reliance, x_growth=best.reliance,
                         x_persistence=policies[a].reliance,
                         x_near_min=min(r.reliance for r,b in zip(policies,good) if b),
                         x_near_max=max(r.reliance for r,b in zip(policies,good) if b),
                         s_private=s[0],s_resident=s[-1],s_growth=s[-2],
                         s_max=s[a], growth_gain=best.growth-grid[0].growth,
                         s_gain_growth=s[-2]-s[0],s_gain_resident=s[-1]-s[0],
                         s_regret_growth=s[a]-s[-2],s_regret_resident=s[a]-s[-1], check=err))
    table(out/"policies.csv",all_rows)
    table(out/"survival.csv",top)


def main():
    run(read("configs/finite.json"), Path("results/finite"))


if __name__=="__main__":
    main()
