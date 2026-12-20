"""Compile, independently check coefficients, and export the F4 stability bounds."""
from __future__ import annotations

import argparse
import csv
from fractions import Fraction as Q
from io import StringIO
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from genesis.conventions import Binary
from genesis.maintenance import jacobian, Root
from .formation import OUT

SCALE = 10**12


def exact(local, error, t):
    op = Binary(Q(".836"), Q(".342"), local*Q(".70965"), local*Q(".228285"), 1-2*error)
    state = Root.trial(op, Q(1), t)
    w2 = (state.f/op.nu-state.H)/(state.xi*state.Q)

    def at(w):
        y = np.array([Q(1), t, state.f/state.E, state.f, w, w/state.C, state.C*w, w],
                     dtype=object)
        return jacobian(op, y, capped=True)[1:, 1:]

    # The top three rows of the similarity transform are affine in w^2.
    # The last four are independent of w. Evaluate with no square roots.
    a, J = at(Q(0)), at(Q(1))
    J[:3] = a[:3]+w2*(J[:3]-a[:3])
    # Newton identities, independent of the C++ expansion by partial permutations.
    coeff, traces, power = [Q(1)], [], np.eye(7, dtype=object)
    for k in range(1, 8):
        power = power @ J
        traces.append(np.trace(power))
        coeff.append(-sum(v*z for v,z in zip(coeff, reversed(traces)))/k)
    return [*J.ravel(), *reversed(coeff)]


def verify(target):
    pts = [(i*10**10, j*10**8, k*10**9)
           for i in (0, 2, 60, 100) for j in (0, 30, 200) for k in (479, 840, 1000)]
    for p in pts:
        out = subprocess.check_output([target, "point", *map(str, p)], text=True)
        bounds = list(csv.reader(StringIO(out)))
        expected = exact(*(Q(k, SCALE) for k in p))
        if len(bounds) != len(expected):
            raise ValueError("invalid number of scalars")
        for i, ((lo, hi), value) in enumerate(zip(bounds, expected)):
            if not int(lo) <= value*SCALE <= int(hi):
                raise ArithmeticError(f"discrepancy at {p} index {i}")


def build(target, sanitize=False):
    extra = ["-fsanitize=undefined", "-fno-sanitize-recover=all"] if sanitize else []
    subprocess.run([os.getenv("CXX", "c++"), "-O3", "-Wall", "-Wextra", "-std=c++17",
                    *extra, str(Path(__file__).with_name("steady_stability.cpp")), "-o", str(target)], check=True)


def run(target, complete=False):
    options = ["all"] if complete else []
    result = subprocess.check_output([target, *options], text=True)
    rows = [dict((k, int(v)) for k,v in row.items()) for row in csv.DictReader(StringIO(result))]
    if len(rows) != 20:
        raise ValueError("incomplete stability proof")
    for i, row in enumerate(rows):
        if any(row[k]<=0 for k in row if k.startswith("gap")):
            raise ValueError("nonpositive Schur margin")
        if (row["scale"], row["lambda_low"], row["lambda_high"], row["t_low"],
            row["t_high"], row["mu_low"], row["mu_high"]) != (
                SCALE, i*SCALE//20, (i+1)*SCALE//20, 479*SCALE//1000, SCALE, 0, SCALE//50):
            raise ValueError("invalid domain")
        if complete and row["exclude"] != 0:
            raise ValueError("unrequested pruning")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--all", action="store_true", help="also check without pruning")
    parser.add_argument("--sanitize", action="store_true")
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as temp:
        binary = Path(temp)/"stability"
        build(binary, args.sanitize)
        verify(binary)
        (OUT/"stability.csv").write_text(run(binary), encoding="ascii")
        if args.all:
            (OUT/"stability-all.csv").write_text(run(binary, True), encoding="ascii")
