"""Small engineering pilot, used to choose batch sizes and candidate outcomes."""
from dataclasses import replace
from pathlib import Path

import numpy as np

from genesis.cohorts import Cohorts
from genesis.policies import Habitat

from .common import table


def main():
    ref=Habitat()
    results=[]
    for j,(k,q) in enumerate([(32,.01),(128,.01),(128,.12),(128,.35),(128,.8),(512,.12)]):
        h=replace(ref,capacity=k,rule=replace(ref.rule,switch=q))
        w=256
        seed=65041+j
        run=Cohorts(h,seed,w)
        for t in range(360):
            frame=run.step().values
            if t in (1,9,29,59,119,179,359):
                keys=["n","reliance","signed_reliance","sensor","signed_sensor",
                      "record_effect","deep_effect","cue_gain","record_gain","deep_gain"]
                results.append(dict(seed=seed,capacity=k,switch=q,worlds=w,t=t,
                               active=(frame["n"]>0).mean(),
                               **{key:frame[key].mean() for key in keys}))
    table(Path("results/pilot/cohorts.csv"),results)


if __name__=="__main__":
    main()
