"""A second reading of Project Genesis D1a, using only the local table.

See phase2/reading/15-flight.md for attribution (CC BY 4.0) and assumptions.
This is one descriptive count per processed flight, not an inference on birds.
"""
import csv
from fractions import Fraction
from pathlib import Path


def beats_both(average, center, delta2):
    return center > average and (center - average) ** 2 > average**2 * delta2


def counts(rows, cap):
    # A deliberately wider relative interval than the output precision in
    # experiments/common.py. Only protects against printing, not GPS errors.
    eps = Fraction(1, 10_000_000)
    lo, hi = 1 - eps, 1 + eps
    used = better_mean = better_both = 0
    for row in rows:
        if (row["arm"], row["spec"], row["subjects"], row["status"]) != (
            "chain", "main", "2", "ok"
        ):
            continue
        separation, a, c, d2 = (Fraction(row[key]) for key in
                                ("mean_m", "individual", "center", "delta2"))
        if cap is not None:
            if separation * lo > cap:
                continue
            if separation * hi > cap:
                raise ArithmeticError("rounded separation straddles the cutoff")
        used += 1
        decisions = set()
        for scale_a, scale_c in ((lo, hi), (hi, lo)):
            am, cm = a * scale_a, c * scale_c
            decisions.add((cm > am, beats_both(am, cm, d2 * scale_a)))
        if len(decisions) > 1:
            raise ArithmeticError("classification sensitive to printing")
        mean, both = decisions.pop()
        better_mean += mean
        better_both += both
    return used, better_mean, better_both


def main():
    path = Path(__file__).resolve().parents[2] / "results/flights/measures.csv"
    with path.open(encoding="utf-8", newline="") as inp:
        rows = list(csv.DictReader(inp))
    print("mean_m_cutoff,flights,higher_than_average,higher_than_both")
    for cap in (250, None):
        print(cap if cap is not None else "all", *counts(rows, cap), sep=",")


if __name__ == "__main__":
    main()
