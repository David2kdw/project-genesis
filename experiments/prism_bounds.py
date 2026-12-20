"""H4c/d. Enclose the normal *formula* given certified deterministic cut brackets.

These are arithmetic bounds. No finite-population error or sample variance
is included. Recompute from the archived integer brackets, not any score.
"""
from __future__ import annotations

import csv
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

from .common import table
from .moving_proof import quantities,sqrt,alternating
from .provision_proof import SCALE,Box,num,ceil

MOVING = Path("results/moving")
PRISM = Path("results/prism")


@lru_cache
def noise(setting):
    # H4b eq. (5), eigenvalue 1, exactly six labels, all losers retry.
    T = quantities(3,1,setting)
    n,P,p,r = (T[k] for k in ("theta","load","same","r"))
    g,R,q,x = num(".99"),num(".97"),num(".125"),num(setting)
    b = g*R*(p-q)
    j = q+(p-q)*n/2
    mean = g*(1+R*(j-x))
    V = mean+2*g*g*R*j*(1-x)-mean*mean
    H = (n*V/6-b*b*n*n*n/216)/(P*P)+(1-n/P)/(6*n)
    return sqrt(6*H/(r*r-1))


@lru_cache
def coefficient():
    pi = 16*alternating(num(Fraction(1,5)),True)-4*alternating(num(Fraction(1,239)),True)
    return sqrt(num(2)/pi)


def two_sided(z):
    # int_0^z exp(-u^2/2) du. Terms decrease for all z^2 <= 3.
    if z.lo<0 or (z*z).hi>3*SCALE:
        raise ValueError("outside decreasing series")
    v = z*z/2
    term,total = z,num(0)
    for i in range(80):
        total += (-1)**i*term/(2*i+1)
        term *= v/(i+1)
    return 1-coefficient()*Box(total.lo,(total+term/161).hi)


def enclose(key,setting,bounds,scale):
    sd = noise(setting)
    den = int(bounds["denominator"])
    a = num(Fraction(int(bounds["lower"]),den))
    b = num(Fraction(int(bounds["upper"]),den))
    if not 0<a.hi<b.lo:
        raise ArithmeticError("cut bracket")
    z = scale*Box(a.lo,b.hi)/sd
    # Monotonicity avoids reusing an uncertain interval across all terms.
    p = Box(two_sided(Box(z.hi,z.hi)).lo,two_sided(Box(z.lo,z.lo)).hi)
    d = 10**13
    out = dict(**key,denominator=d)
    for k,w in (("noise",sd),("z",z),("prob",p)):
        out[k+"_lo"] = w.lo*d//SCALE
        out[k+"_hi"] = ceil(w.hi*d,SCALE)
    return out


def read_rows(path):
    with path.open() as f:
        yield from csv.DictReader(f)


def intervals():
    for v in read_rows(MOVING/"comparisons.csv"):
        yield enclose(dict(setting=v["setting"],p=int(v["p"])),v["setting"],v,num(1))


def stochastic_inputs():
    preds = {r["id"]:r for r in read_rows(PRISM/"predictions.csv")}
    for v in read_rows(PRISM/"brackets.csv"):
        index = v["id"]
        row = preds.pop(index)
        yield enclose(dict(id=index),row["setting"],v,sqrt(num(int(row["K"]))))
    if preds:
        raise ValueError("missing bracket")


if __name__=="__main__":
    table(MOVING/"formula.csv",intervals())
    table(PRISM/"formula.csv",stochastic_inputs())
