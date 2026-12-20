"""Post-hoc H4g repeat. No replacement of the original predictions or path draws."""
from __future__ import annotations

import numpy as np

from genesis.randomness import stream
from .common import table
from .parts_clock import grid,oscillator
from .parts_compare import data
from .parts_plan import design,keys,OUT,GRIDS


def main():
    cfg,trials,scales = design()
    lookup,costs = keys(trials,scales)
    j = lookup["once_four_320","theory"]
    if j!=7:
        raise ArithmeticError("unexpected comparison index")
    n,freq,stop = 262144,1024,cfg["clock"]["stop"]
    v = oscillator(stream(71735277003,"repeat",str(j)),costs[j],n,freq,stop)
    out = []
    for m,f in (GRIDS[-1],(3072,1280),(6144,2560)):
        t,s,res = grid(costs[j],m,f,stop=stop)
        if res["terminal"]>1.e-8 or res["most_negative"]< -1.e-7 or res["increase"]>1.e-8:
            raise ArithmeticError("failed refinement")
        for q in data(v,s,t,stop):
            diff = q["measured"]-q["target"]
            out.append(dict(clock=j,n=n,freq=freq,stop=stop,m=m,grid_freq=f,
                            censored=(v[:,0]<0).sum(),coarse_censored=(v[:,1]<0).sum(),**q,
                            diff=diff,z=diff/q["mcse"] if q["mcse"] else None))
    table(OUT/"repeat.csv",out)
    np.savez_compressed(OUT/"repeat.npz",columns=["fine","coarse"],clock_7=v)


if __name__=="__main__":
    main()
