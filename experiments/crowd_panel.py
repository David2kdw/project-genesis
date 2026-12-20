"""Independent offers, same finite observation scheme as G2."""
from math import ceil,floor,log
from pathlib import Path

from genesis.assembly import Scheme
from .assembly_panel import Cell,design as history
from .common import read


OUT = Path("results/crowding")
CONFIG = Path("configs/crowding.json")
METHODS = ("matched","assembly","family","collision")
HISTORY = "collision"


def design():
    config = read(CONFIG)
    cells = [c for c in history()[1] if c.case==HISTORY]
    if not cells or any(c.rule!=Scheme(**config["baseline"]) for c in cells):
        raise ValueError("G2 baseline mismatch")
    for case,change in config["cases"].items():
        p = Scheme(**(config["baseline"]|change))
        rho = p.perron()[0]
        for power in config["power"]:
            if power%2:
                raise ValueError("need integer root")
            H = 2**(power//2)
            date = floor(log(H)/log(rho))
            cap = ceil(log(4*H)/log(rho))+max(600,ceil(20/log(rho)))
            cells.append(Cell(case,p,"collision",power,config["sample"],date,cap,
                              case+"_"+str(power),True))
    return config,cells


def fields(c,method):
    return c.fields()|dict(scope="retrospective" if c.case==HISTORY else "new",method=method)
