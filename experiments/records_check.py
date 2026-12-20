"""Follow-up diagnostics after boundary-search failure and one MC discrepancy."""
from __future__ import annotations

from itertools import product
from pathlib import Path

import csv
import numpy as np
from scipy.stats import binomtest

from genesis.randomness import stream
from genesis.records import Rule, Register, first_principles

from .common import stats, table


def main():
    out = Path("results/records")
    # The originally flagged design reduces to independent binary errors.
    r = Rule(write="external", readout="sample")
    s = []
    for i in range(10):
        _, a = first_principles(r, .35, stream(410039, "recheck", str(i)), 1000, 2000, 150)
        s.append(a)
    x = np.concatenate(s)
    correct = round(x.sum()*2000)
    p = 1-r.flip
    data = [dict(design="fresh", worlds=len(x), visits=2000, correct=correct)]
    with (out/"validation.csv").open(encoding="utf8") as f:
        initial = next(row for row in csv.DictReader(f) if row["metric"]=="accuracy"
                       and row["depth"]=="1" and row["readout"]=="sample" and
                       row["write"]=="external" and row["reliance"]=="0.35")
    data.append(dict(design="original", worlds=500, visits=800,
                     correct=round(float(initial["mean"])*500*800)))
    for item in data:
        n=item["worlds"]*item["visits"]
        item["probability"]=p
        item["observed"]=item["correct"]/n
        item["binomial_z"]=(item["observed"]-p)/np.sqrt(p*(1.-p)/n)
        item["unadjusted_p"]=binomtest(item["correct"], n, p).pvalue
    table(out/"check.csv",data)


if __name__ == "__main__":
    main()
