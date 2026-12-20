"""H3b extension. Select complete common layers, certify adjacent brackets."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .common import read,table
from .transfer import design as upstream,records
from .provision_proof import num,a,b,cover,check
from .across import CODES,follow,with_equal_shares

OUT = Path("results/balance")
RAW = Path("runs/balance")


def margins():
    z = num("1/6")
    for k in (23,24):
        y = cover(z*(a+b*z*(1-num(1)/k)))
        yield check("initial",str(k),z-y if k==23 else y-z)
    c = b*z/(24*a)
    # Since ||q-u||_2^2 <= 1 and ||q-u||_1 <= 2, G_1 >= M-3 c^2.
    lower = num("23/24")-3*c*c
    yield check("balanced","forward",cover(z*(a+b*z*lower))-z)
    yield check("balanced","comparison",a/b+lower-num(".75"))
    # At .256 using 23 labels already gives a strict increase,
    # hence a negative margin at 1/6 is on the low side of the saddle.
    u = num(".256")
    yield check("above","23",cover(u*(a+b*u*num("22/23")))-u)


@dataclass(frozen=True)
class State:
    name: str
    i: int
    counts: np.ndarray

    @property
    def r(self):
        return self.counts.shape[1]


def design():
    cfg = read("configs/balance.json")
    old,cohorts = upstream()
    cells = []
    for c in cohorts:
        v,_,_ = records(old,c)
        for i,z in enumerate(v):
            if (len(z)>=cfg["min_labels"] and z[0,0]>=0 and (z[:,:2]==z[0,0]).all()
                and (z[:,4:].sum(0)==c.K).all() and (z[:,4:]>0).all()):
                cells.append(State(c.name(),i,z[:,[5,4]].T.astype(np.int64)))
    if (len(cells)!=97 or {u.name for u in cells}!={"high_favored_65536"}
        or cfg["base"]!=65536 or cfg["multiplier"]!=6):
        raise ArithmeticError("different selection from design")
    return cfg,cells


def fluid(cfg,cells):
    K = cfg["base"]*cfg["multiplier"]
    r = max(v.r for v in cells)
    initial = np.zeros((len(cells),2,r))
    for i,v in enumerate(cells):
        initial[i,:,:v.r] = v.counts/K
    for arm in cfg["arms"]:
        if arm=="mirror":
            x = with_equal_shares(initial,"current")
            x[:,1] = initial[:,0]
        else:
            x = with_equal_shares(initial,arm)
        t = [0]+cfg["times"]
        z,h,c,m = follow(x,t)
        for i,v in enumerate(cells):
            for j,date in enumerate(t):
                n,e,G = z[i,j]
                yield dict(case=v.name,history=v.i,r=v.r,arm=arm,time=date,
                           density=n,exposure=e,potential=G,status=CODES[h[i]],
                           step=c[i],margin=m[i] if h[i]==4 else None)


if __name__=="__main__":
    table(OUT/"certificate.csv",margins())
    table(OUT/"fluid.csv",fluid(*design()))
