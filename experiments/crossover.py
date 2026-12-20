"""Shared cases, profiles and key naming for the joint-scale evaluation."""
from __future__ import annotations

from dataclasses import dataclass
from math import sqrt
from pathlib import Path

import numpy as np

from genesis.crossover import project
from genesis.exchange import Competition, GAP_COEFFICIENT
from genesis.offer_time import constants
from genesis.slow import T0
from .common import read

OUT = Path("results/crossover")
CONFIG = "configs/crossover.json"
BLOCK = 64


@dataclass(frozen=True)
class Cell:
    h: float
    opening: str
    power: int
    n: int

    @property
    def H(self):
        return 1<<(self.power//2)

    @property
    def error(self):
        return self.h/sqrt(self.H)

    def name(self, share=False):
        prefix = f"h{round(self.h*16):02}_{self.opening}"
        return prefix if share else f"{prefix}_{self.power}"

    def initial(self):
        if self.opening!="mixture":
            raise ValueError("fixed opening required")
        z = np.zeros((2,2,3),dtype=np.int64)
        for i,count in enumerate((3*self.H//4,self.H//4)):
            valid = round(T0*count)
            z[i,i,i],z[i,i,2] = valid,count-valid
        return z

    def descriptors(self):
        return dict(cell=self.name(),h=self.h,opening=self.opening,power=self.power,
                    K=self.H**2,mu=self.error,n=self.n)

    def forecasts(self):
        raw = Competition.limit(GAP_COEFFICIENT*self.h**2)
        fixed = constants(self.error)
        adjusted = project(fixed,self.H)
        if self.opening=="mixture":
            initial = self.initial()/self.H
            scalar = fixed.mean(fixed.size(initial))
            joint_start = (.75,.25)
            finite_start = adjusted.amplitudes(initial)
        else:
            scalar = fixed.mean()
            joint_start = finite_start = self.opening
        return scalar, [(self.name(True),raw,joint_start,1.),
                        (self.name(),adjusted.law,finite_start,adjusted.ratio)]


def design():
    config = read(CONFIG)
    cases = [Cell(h,opening,power,n) for h in config["h"]
             for opening in config["openings"] for power,n in config["size_trials"]
             if h/2**(power/4)<=config["max_error"]]
    if any(c.power%2 for c in cases) or len({c.name() for c in cases})!=len(cases):
        raise ValueError("nonunique or invalid capacity")
    return config,cases


def profile(times, mass, diff):
    """Bias is zero after absorption in unconditional averages."""
    if mass.shape!=diff.shape or mass.ndim!=2 or mass.shape[1]!=len(times):
        raise ValueError("profile alignment")
    n = len(mass)
    live = mass>0
    x = diff/np.where(live,mass,1)
    if np.any(abs(x)>1+1.e-12) or np.any(mass<0):
        raise ValueError("nonphysical amplitudes")
    for j,t in enumerate(times):
        ok = live[:,j]
        row = dict(time=t,n=n,at_risk=ok.sum())
        for name,col in (("live",live[:,j]),("activity",mass[:,j]),
                         ("bias",x[:,j]),("absolute",abs(x[:,j]))):
            row[name] = col.mean()
            row["se_"+name] = col.std(ddof=1)/sqrt(n)
            if name!="live":
                row["conditional_"+name] = col[ok].mean() if ok.any() else ""
        yield row
