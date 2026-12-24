"""Recalculate the two past-cone intersections in Rauch et al. (2018).

Uses sky positions, redshifts and cosmology in arXiv:1808.05966v1,
especially supplement p.12 and Table II. No Bell statistic is estimated.
"""
from __future__ import annotations

import argparse
import math
from pathlib import Path

from scipy.constants import Julian_year, parsec
from scipy.integrate import quad
from scipy.optimize import brentq

from .tables import dump

OUT = Path(__file__).resolve().parents[1] / "results" / "quasars"

# (RA degrees, Dec degrees, z). Use redshifts in supplement text.
A1 = (58.127300, -7.183976, 0.9635389)
A2 = (66.195175, 0.601758, 0.268)
B = (127.923750, 52.754860, 3.9114)
H_TIME = parsec * 1e6 / (67.74 * 1000) / Julian_year / 1e9  # Gyr
MATTER, RAD = 0.3089, 9.16e-5
VAC = 1-MATTER-RAD   # enforce flatness


def cos_angle(a, b):
    ra1, dec1 = map(math.radians, a[:2])
    ra2, dec2 = map(math.radians, b[:2])
    x = math.sin(dec1)*math.sin(dec2) + math.cos(dec1)*math.cos(dec2)*math.cos(ra1-ra2)
    return min(1., max(-1., x))


def time(scale, conformal, vac=VAC):
    """Age or conformal time, both in Gyr here. Matter, radiation, vacuum."""
    def f(a):
        return (1. if conformal else a) / math.sqrt(RAD + MATTER*a + vac*a**4)

    return H_TIME * quad(f, 0., scale, epsabs=1.e-12, epsrel=1.e-12)[0]


def compare(a, b, vac=VAC):
    """Event C is the latest possible common ancestor, given direct rays."""
    ca = cos_angle(a, b)
    age = time(1., False, vac)
    eta0 = time(1., True, vac)
    sa, sb = (1/(1+x[2]) for x in (a, b))
    ta, tb = time(sa, False, vac), time(sb, False, vac)
    xa, xb = (eta0 - time(s, True, vac) for s in (sa, sb))
    d = math.sqrt((xa-xb)**2 + 2*xa*xb*(1-ca))
    ec = eta0 - (xa+xb+d)/2
    if ec < -1e-12:
        raise ValueError("No overlap since scale factor zero")
    sc = brentq(lambda u: time(u, True, vac) - max(ec, 0), 0., 1., xtol=1.e-14)
    tc = time(sc, False, vac)
    return dict(z_A=a[2], z_B=b[2], deg=math.degrees(math.acos(ca)), age=age,
                lookback_A=age-ta, lookback_B=age-tb, lookback_C=age-tc,
                earlier_minus_C=min(ta, tb)-tc, age_C=tc)


def results():
    for pair, a in enumerate((A1, A2), 1):
        for which, vac, left, right in (
            ("flat", VAC, a, B),
            ("printed_omega", 0.6911, a, B),
            ("rounded_z", VAC, (*a[:2], round(a[2], 3)), (*B[:2], round(B[2], 3))),
        ):
            yield dict(pair=pair, variant=which, **compare(left, right, vac))
        rounded = compare(a, B)
        for col in ("age", "lookback_A", "lookback_B", "lookback_C", "earlier_minus_C", "age_C"):
            rounded[col] *= 14.43/H_TIME
        yield dict(pair=pair, variant="rounded_time", **rounded)
    yield dict(pair=2, variant="other_zA", **compare((*A2[:2], .31), B))


def run(out):
    out.mkdir(parents=True, exist_ok=True)
    dump(out, "overlap", list(results()))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUT)
    run(p.parse_args().out)
