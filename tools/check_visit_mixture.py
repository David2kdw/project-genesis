"""Verify I4o including all I4n comparisons. Run python -S -m tools.check_visit_mixture."""
import argparse
import csv
from fractions import Fraction as Q
from io import StringIO

from genesis.reciprocal import mixture_bounds
from .check_visit_turn import OUT,verify as turn,check,fmt


def verify():
    for row in turn():
        b = row["budget"]
        u,v,k = mixture_bounds(b)
        check(u<=v<=Q(row["stationary_hi"]))
        check(Q(row["uniform_lo"])<=u<=Q(row["uniform_hi"]))
        lo,hi = Q(row["first_lo"]),Q(row["first_hi"])
        result = "first" if hi<u else "second" if v<lo else "unresolved"
        yield dict(group=row["group"],budget=b,first_lo=row["first_lo"],first_hi=row["first_hi"],
                   mix_cap=k,mix_lower=fmt(u,False),mix_upper=fmt(v,True),
                   relative_width=fmt(v/u-1,True),mix_best=result,
                   stationary_best=row["stationary_best"])


def main(write):
    rows = list(verify())
    out = StringIO()
    f = csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator="\n")
    f.writeheader()
    f.writerows(rows)
    print(out.getvalue())
    path = OUT/"mixture.csv"
    if write:
        path.write_text(out.getvalue(),encoding="utf8")
    else:
        check(path.read_text(encoding="utf8")==out.getvalue())


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write",action="store_true")
    main(p.parse_args().write)
