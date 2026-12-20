"""Study design, shared between the G forecast, finite trials and scoring."""
from __future__ import annotations

from dataclasses import dataclass, replace
from math import ceil, floor, log
from pathlib import Path

from genesis.assembly import Scheme
from .common import read

OUT = Path("results/assembly")
CONFIG = Path("configs/assembly.json")
WEIGHT = .25
LABELS = ("early","root","large","date","last")


@dataclass(frozen=True)
class Cell:
    case: str
    rule: Scheme
    placement: str
    power: int
    n: int
    date: int
    cap: int
    curve: str
    growing: bool

    @property
    def K(self):
        return 2**self.power

    @property
    def H(self):
        return 2**(self.power//2)

    @property
    def thresholds(self):
        return [ceil(self.K**.375),self.H,4*self.H]

    @property
    def name(self):
        return self.case+"_"+str(self.power)

    def fields(self):
        return dict(cell=self.name,case=self.case,power=self.power,H=self.H,n=self.n,
                    scope=("adverse" if self.placement=="collision" else
                           "growing" if self.growing else "control"),
                    date=self.date,cap=self.cap,curve=self.curve)


def design():
    cfg = read(CONFIG)
    cells = []
    common = Scheme(**cfg["growth"])
    rho0 = common.perron()[0]
    unique = {}
    for case,change in cfg["cases"].items():
        p = Scheme(**(cfg["growth"]|change))
        n = cfg["primary_sample"] if case in cfg["primary"] else cfg["sample"]
        allocation = "collision" if case in cfg["adverse"] else "matching"
        rho = p.summary()["rho"]
        growing = rho>1.
        # Late arrivals can differ by offset, loss or placement. This unlabelled
        # prediction uses matching even for the adverse allocation.
        canonical = unique.setdefault(replace(p,reader_law=None,loss=0.),case)
        for power in cfg["power"]:
            if power%2:
                raise ValueError("need integer root")
            k,h = 2**power,2**(power//2)
            if growing:
                date = floor(log(h)/log(rho))
                cap = ceil(log(4*h)/log(rho))+max(600,ceil(20/log(rho)))
                curve = canonical+"_"+str(power)
            else:
                date = floor(log(h)/log(rho0))
                cap = 1200+ceil(30*log(k))
                curve = ""
            cells.append(Cell(case,p,allocation,power,n,date,cap,curve,growing))
    return cfg,cells
