"""Two old eclipses, two published fits. No astronomical reduction here.

A few numbers from Stephenson/Morrison/Hohenkerk (2016) S10, S13, S15,
https://doi.org/10.1098/rspa.2016.0404 and Morrison et al. (2021) S2, S5,
https://doi.org/10.6084/m9.figshare.13885863.v2. CC BY 4.0
https://creativecommons.org/licenses/by/4.0/ . Adaptation: select two rows
of limits and the first cubic in each version, compute comparisons in s.
See results/eclipses for date conventions, uncertainty and caveats.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as Q
from pathlib import Path
from zipfile import ZipFile

from .tables import dump

OUT = Path(__file__).resolve().parents[1] / "results" / "eclipses"
# (year, elapsed days from Jan 1, year length in days, lower, upper)
# Astronomical numbering, Julian dates. Use May 1 for Apr 30/May 1.
LU = (-708, 198, 366, 20160, 21100)
BABYLON = (-694, 120, 365, None, 19950)
FITS = {
    2016: (-720, 400, "20550.593 -21268.478 11863.418 -4541.129"),
    2020: (-720, -100, "20371.848 -9999.586 776.247 409.160"),
}
SOURCE = {
    2016: ("rspa20160404supp2.zip", ""),
    2020: ("rspa20200776_si_002.zip", ".2020"),
}


def check_source(folder: Path):
    """Optional: compare constants against both sets of ASCII tables."""
    for v, (name, suffix) in SOURCE.items():
        with ZipFile(folder / name) as z:
            def row(table, key):
                rows = z.read(f"Table-S{table}{suffix}.txt").decode("ascii").splitlines()
                matches = [r.split() for r in rows if r.split()[:len(key)] == key]
                if len(matches) != 1:
                    raise ValueError((name, table, matches))
                return matches[0]

            start, end, coeff = FITS[v]
            actual = list(map(Q, row(15, ["1"])[1:7]))
            if actual != [start, end, *map(Q, coeff.split())]:
                raise ValueError((v, actual))
            if tuple(map(int, row(10, ["10", str(LU[0])])[2:4])) != (LU[4], LU[3]):
                raise ValueError(f"{v} Lu")
            if v == 2016 and int(row(13, ["13", str(BABYLON[0])])[3]) != BABYLON[4]:
                raise ValueError("2016 Babylon")


def date(record, offset=0):
    year, day, length, _, _ = record
    return year + Q(day+offset, length)


def value(version, y):
    start, end, coeff = FITS[version]
    if not start <= y < end:
        raise ValueError("first interval only")
    a, b, c, d = map(Q, coeff.split())
    x = Q(y-start, end-start)
    return a + x*(b + x*(c + d*x))


def days():
    return sum(365+int(y % 4 == 0) for y in range(LU[0], BABYLON[0])) - LU[1] + BABYLON[1]


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    points, slopes = [], []
    for v in FITS:
        for place, record in (("Lu", LU), ("Babylon", BABYLON)):
            for when, y in [("year_only", Q(record[0]))] + [
                    (f"day{i:+}", date(record, i)) for i in (-1, 0, 1)]:
                value_here = value(v, y)
                points.append(dict(table=v, location=place, time=when, year=float(y),
                                   seconds=float(value_here),
                                   above_lower="" if record[3] is None
                                   else float(value_here-record[3]),
                                   below_upper=float(record[4]-value_here)))
        fall = value(v, date(LU)) - value(v, date(BABYLON))
        slopes.append(dict(table=v, approx_days=days(), fall_seconds=float(fall),
                           ms_per_day=float(-1000*fall/days())))
    dump(out, "two", points)
    dump(out, "interval", slopes)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, help="Optional folder with original supplement ZIPs.")
    p.add_argument("--out", type=Path, default=OUT)
    a = p.parse_args()
    if a.source:
        check_source(a.source)
    run(a.out)
