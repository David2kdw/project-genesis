"""Freeze refined conditional forecast means for H4i."""
from .common import table
from .parts_clock import grid
from .parts_plan import design,keys
from .parts_replay import OUT,potential
from .parts_score import read


def main():
    _,cells,stats = design()
    lookup,clocks = keys(cells,stats)
    frozen = {int(r["clock"]):float(r["mean"]) for r in read("forecast")}
    rows = []
    for c in cells:
        if c.m!=320 or not c.growing:
            continue
        j = lookup[c.name(),"theory"]
        p = potential(stats[c.family],c.h/c.m)
        last = frozen[j]
        for m,f in ((3072,1280),(6144,2560)):
            _,_,q = grid(clocks[j],m,f,stop=96)
            if q["terminal"]>1.e-8 or q["most_negative"]< -1.e-7 or q["increase"]>1.e-8:
                raise ArithmeticError("failed refinement")
            rows.append(dict(family=c.family,variant=c.variant,clock=j,original=frozen[j],
                             backward=p.initial,change=q["mean"]-last,**q))
            last = q["mean"]
            print(j,m,last,flush=True)
    table(OUT/"means.csv",rows)


if __name__=="__main__":
    main()
