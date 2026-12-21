"""Apply an archived I4m score to an equal-visit histogram.

Read docs/theory/affine-visits.md. This presumes a previously verified
witnesses.json and certified.csv. Use tools/check_affine.py to verify them.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass
from fractions import Fraction as Q
import json
from pathlib import Path

from .finite import integer


@dataclass(frozen=True, slots=True)
class Score:
    """Integer score for the fraction of *eligible* fields, after subtraction.

    The limits bound minimax squared risk under the stated model.
    They are not a confidence interval on any individual estimate.
    """
    visits: int
    fields: int
    floor: Q
    denominator: int
    intercept: int
    values: tuple[int,...]
    lower: Q
    upper: Q

    def estimate(self,histogram):
        """One integer per count 0 through visits, including zero reports."""
        v = [integer(x,"frequency",0) for x in histogram]
        if len(v)!=self.visits+1 or sum(v)!=self.fields:
            raise ValueError("histogram does not match the survey design")
        if self.upper>=Q(1,4):
            return Q(1,2)
        total = self.intercept*self.fields
        k = len(self.values)-1
        total += sum(x*self.values[min(j,k)] for j,x in enumerate(v))
        y = 1-Q(total,self.fields*self.denominator)
        return min(Q(1),max(Q(0),y))


def archived(visits,fields,floor,folder="results/visit_equal"):
    """Look up exact design. Supply floor as a Fraction or decimal/fraction string."""
    m = integer(visits,"visits")
    n = integer(fields,"fields")
    if not isinstance(floor,(Q,str)):
        raise ValueError("give the visibility floor as a fraction or string")
    e = Q(floor)
    folder = Path(folder)
    def match(row):
        return (int(row["visits"]),int(row["fields"]),Q(row["floor"]))==(m,n,e)
    with (folder/"certified.csv").open(encoding="utf8") as f:
        rows = [r for r in csv.DictReader(f) if match(r)]
    if len(rows)!=1:
        raise ValueError("need one archived certificate for the exact design")
    r = rows[0]
    data = json.loads((folder/"witnesses.json").read_text(encoding="utf8"))
    a, = (x for x in data["cells"] if match(x))
    return Score(m,n,e,data["score"],a["intercept"],tuple(a["score"]),
                 Q(r["lower"]),Q(r["upper"]))
