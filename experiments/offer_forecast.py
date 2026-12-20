"""F5a. Critical lifetime predictions in sqrt(K) rounds. Generate before sampling."""
from functools import lru_cache
from math import sqrt
from pathlib import Path

import numpy as np

from genesis.offer_time import constants, gap, unit_mean, unit_second
from .common import read, table

PATH = Path("results/offer_time")
CONFIG = "configs/offer_time.json"


def specifications():
    cfg = read(CONFIG)
    for set_id in ("main","sparse"):
        for error, start in cfg[set_id]["conditions"]:
            for power,n in cfg[set_id]["size_trials"]:
                yield set_id, error, start, power, n


@lru_cache(maxsize=None)
def universal(size):
    mean = unit_mean(size)
    return mean,sqrt(unit_second(size)-mean**2)


def predictions():
    for set_id, error, start, power, n in specifications():
        model = constants(error)
        K = 1 << power
        H = sqrt(K)
        source = model.rule.founders(0. if start=="fair" else 1.)
        if start=="opposed":
            source = source[:,::-1]
        x = model.size(source*(H if set_id=="main" else 1.))
        limit = np.inf if set_id=="main" else x
        avg,sd = universal(limit)
        yield dict(panel=set_id,error=error,opening=start,power=power,K=K,replicates=n,
                   local=model.rule.local,loss=model.loss,variance=model.variance,
                   odd_gap=gap(model.rule) if error else 0,projected=x,
                   target=avg*model.scale,sd=sd*model.scale,
                   expected_mean_se=sd*model.scale/sqrt(n),correction=model.mean(x))


if __name__=="__main__":
    table(PATH/"predictions.csv",predictions())
