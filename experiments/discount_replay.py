"""Exact-stream replay of the selected scalar cell with new passive controls."""
import numpy as np

from genesis.randomness import stream
from .common import table
from .discount_score import effective
from .discount import OUT,RATES
from .saddle import simulate
from .saddle_plan import design,OUT as EARLIER
from .saddle_score import load,plans


def run():
    cfg,candidates = design()
    key = ("again",125000000,0.,"high")
    c, = [r for r in candidates if (r.case,r.K,r.lam,r.start)==key]
    batches = []
    for i in range(0,c.n,cfg["block"]):
        rng = stream(cfg["seed"],"saddle",c.name(),str(i))
        batches.append(simulate(rng,c.rule,c.service,c.B,c.K,c.init,c.init,c.cut,cfg["block"],
                                lam=c.lam,bins=cfg["bins"],discount=True))
    events,controls,first = (np.concatenate(v) for v in zip(*batches,strict=True))
    with np.load(EARLIER/"paths.npz",allow_pickle=False) as path:
        low,end,old = load(path,c)
        np.testing.assert_array_equal(path[c.name()+"_first"],first)
        np.testing.assert_array_equal(path[c.name()+"_events"],events)
        np.testing.assert_array_equal(old,controls[:,0])
    np.savez_compressed(OUT/"replay.npz",cell=c.name(),rates=RATES,controls=controls[:,1:])
    table(OUT/"replay.csv",effective(c,(low,end,controls),plans()[key]["projection"]))


if __name__=="__main__":
    run()
