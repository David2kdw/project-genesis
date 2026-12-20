"""H3a. Selected reciprocal and directed cases at the exact planned starts."""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from genesis.conventions import Convention
from genesis.provision import Users,potential
from .common import read,table
from .provision_proof import OUT


@dataclass(frozen=True)
class Cell:
    case: str
    arm: str
    users: Users
    n: int
    K: int
    times: tuple
    initial: tuple
    matrix: tuple
    scramble: bool

    def name(self):
        return f"{self.case}_{self.arm}_{self.K}"


def design():
    cfg = read("configs/provision.json")
    p = Convention(**cfg["rule"])
    cells = []
    for key,d in cfg["starts"].items():
        m = Users(p,tuple((i,i) for i in d["offsets"]))
        x = np.array(d["counts"])
        prop = x/x.sum()
        for arm in d["arms"]:
            mode = arm.split("_")[0]
            V = m.matrix(d["matrix"]) if mode=="matrix" else m.policy(mode,d.get("groups"))
            if arm.endswith("_uniform"):
                V = np.full_like(V,prop@V@prop)
            for h in d["multipliers"]:
                c = Cell(key,arm,m,d["n"],h*d["capacity"],tuple(cfg["checks"]),
                         tuple(map(int,x*h)),tuple(map(tuple,V)),arm.endswith("_shuffle"))
                if len(c.initial)!=m.k or sum(c.initial)>c.K or c.n%cfg["block"]:
                    raise ArithmeticError("invalid data")
                cells.append(c)
    return cfg,cells


def profiles():
    seen = set()
    for c in design()[1]:
        if (c.case,c.arm) in seen:
            continue
        seen.add((c.case,c.arm))
        x = np.array(c.initial)/c.K
        V = np.array(c.matrix)
        q = c.users.path(x,x,V,max(c.times),c.scramble)
        B = c.users.effective(V)
        for t,y in enumerate(q[1:]):
            if t not in c.times and t>200 and t%10:
                continue
            u = y/y.sum()
            z = q[t]/q[t].sum()
            e = u@B@z
            G = None
            if np.array_equal(B,B.T) and B.min()>=0:
                G = potential(B,u,z)[2]
            yield dict(case=c.case,arm=c.arm,T=t,density=y.sum(),first=u[0],
                       effective=e,G=G,concentration=u@u)


if __name__=="__main__":
    table(OUT/"profiles.csv",profiles())
