"""H4h. Third setting and independent paths using the original prism kernel."""
from __future__ import annotations

import argparse

import numpy as np

from .common import read,table
from .critical_sample import FIELDS
from .critical_score import load
from .prism_plan import prepare,plan
from .prism_sample import sample
from .prism_bounds import read_rows,enclose,num,sqrt
from .terminal import OUT,compute,score

DRAWS = OUT/"fresh_paths.npz"


def settings():
    cfg = read("configs/terminal.json")
    cfg["settings"] = [cfg["setting"]]
    return cfg


def design():
    _,cells,rows = prepare(settings(),OUT/"predictions.csv")
    return cells,rows,DRAWS


def forecast(workers):
    cfg,_,rows = plan(settings(),workers,OUT)
    more = []
    for v in read_rows(OUT/"brackets.csv"):
        key = v["id"]
        r = rows[key]
        q = enclose(dict(id=key),r["setting"],v,sqrt(num(int(r["K"]))))
        y = float(r["target"])*q["denominator"]
        if not q["prob_lo"]<y<q["prob_hi"]:
            raise ArithmeticError("missed deterministic target")
        more.append(q)
    if len(more)!=len(rows):
        raise ArithmeticError("incomplete certificates")
    table(OUT/"formula.csv",more)
    compute("fresh")


def draw(workers):
    cells,_,path = design()
    sample(settings(),cells,workers,path)


def check_and_score():
    cells,_,path = design()
    with np.load(path,allow_pickle=False) as p:
        for key,c in cells.items():
            load(c,{c.name()+"_"+k:p[key+"_"+k] for k in (*FIELDS,"observed")})
    score("fresh")


if __name__=="__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("action",choices=("forecast","draw","score"))
    ap.add_argument("--workers",type=int,default=1)
    opts = ap.parse_args()
    if opts.action=="forecast":
        forecast(opts.workers)
    elif opts.action=="draw":
        draw(opts.workers)
    else:
        check_and_score()
