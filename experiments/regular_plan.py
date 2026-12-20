"""Exact preparations for the matched 36-label filters."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from genesis.regular import SIZE,GRAPHS,groups
from .common import read
from .diversity_sample import design as adaptive

OUT = Path("results/regular")
RAW = Path("runs/regular")


@dataclass(frozen=True)
class Cell:
    kind: str
    K: int
    tilt: str
    n: int

    def name(self):
        return f"{self.kind}_{self.K}_{self.tilt}"

    def initial(self):
        if self.K%720:
            raise ValueError("capacity cannot realize uniform start")
        x = np.full((2,SIZE),7*(self.K//720),np.int64)
        if self.tilt!="zero":
            d = {"two":50,"five":20,"past":20}[self.tilt]
            if x[0,0]%d:
                raise ValueError("capacity cannot realize tilt")
            x[int(self.tilt=="past")] += groups(self.kind)*(x[0,0]//d)
        return x


def design():
    cfg = read("configs/regular.json")
    cfg["rule"] = adaptive()["rule"]
    cells = []
    for g in GRAPHS:
        cells.extend(Cell(g,K,"zero",cfg["n"][g]) for K in cfg["K"])
        cells.extend(Cell(g,K,v,cfg["n"]["tilted"]) for v in cfg["tilts"][g] for K in cfg["tilt_K"])
    for c in cells:
        if c.n%cfg["block"] or (20*c.initial().sum(1)!=7*c.K).any():
            raise ArithmeticError("incomplete graph experiment")
    return cfg,cells
