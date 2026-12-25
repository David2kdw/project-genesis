"""Check local ambiguity against a bound suggested by the period study."""
from __future__ import annotations

import argparse
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from ..models.periods import blocks
from .tables import dump

OUT = Path(__file__).resolve().parents[1]/"results"/"periods"
SEED = 775028
A = 1/(1+sqrt(2.))


def predictions():
    """Candidate bound for the nonuniform law t=U^1.5, rescaled to L=1."""
    def f(t):
        return (2./3.)*(t % 1.)**(-1./3.)

    def z(t):
        return f(t)/(f(t)+f(t-A)+f(t+A))

    def one(phi):
        value, err = quad(lambda t: f(t)*phi(z(t)), 0., 1., points=[A, 1-A],
                          epsabs=1e-10, epsrel=1e-10, limit=200)
        assert err < 1e-8
        return value

    return one(lambda v: v), one(lambda v: 2*v-v*v)


def scores(x):
    right = np.array([np.searchsorted(x, x+T)-1 for T in (A, 1-A)])
    first, last = blocks(right)
    return np.mean(np.diff(first) == 0), np.mean(first != last)


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    data = []
    skew = predictions()
    for n in (512, 8192, 131072):
        for k in range(32):
            x = np.sort(np.random.default_rng([SEED, k]).random(n))
            for law, dates, (D, U) in [("uniform", x, (1/3, 5/9)), ("skew", x**1.5, skew)]:
                d, u = scores(dates)
                data.append(dict(n=n, law=law, run=k, D_n=d, U_n=u, D=D, U=U))
        d, u = scores((np.arange(n)+.5)/n)
        assert d == u == 0.
        data.append(dict(n=n, law="grid", run=0, D_n=d, U_n=u, D=0, U=0))
    dump(out, "companions", data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args()
    run(args.out)
