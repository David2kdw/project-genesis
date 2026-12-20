"""Independent short records for H2e."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from .audience import library
from .audience_sample import ARMS,FIELDS,draw
from .induction_plan import cases

RAW = Path("runs/induction")


def run(workers):
    cfg,cells = cases()
    library()
    n = cfg["block"]
    RAW.mkdir(exist_ok=True,parents=True)
    with ProcessPoolExecutor(workers) as pool:
        for cell in cells:
            part = []
            for arm in ARMS:
                jobs = [(cfg["seed"],n,cell,arm,j) for j in range(0,cell.n,n)]
                part.append(np.concatenate(list(pool.map(draw,jobs))))
            sample = np.stack(part)
            if sample.shape!=(2,cell.n,len(cell.checks),len(FIELDS)):
                raise ArithmeticError("sample incomplete")
            np.savez_compressed(RAW/(cell.name()+".npz"),times=cell.checks,data=sample)
            print(cell.name(),flush=True)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    run(p.parse_args().workers)
