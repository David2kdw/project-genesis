"""Independent audit of an example in Spiegel & Turner, arXiv:1107.3835v4.

Full calculation in ordinary rate space (adaptive quadrature) and independently
in log-rate space (midpoint rule). All intervals in Gyr, all rates per Gyr.
Run from the repository root with python -m experiments.audit.
"""
from __future__ import annotations

import csv
from math import expm1, log
from pathlib import Path

import numpy as np
from scipy.integrate import quad


def posterior_below(a: float, b: float, lo: float, hi: float, cut: float,
                    independent: float = 0.) -> tuple[float, float]:
    """Bounded log-uniform rate prior. Optional second *unselected* success."""
    if not (0 < lo < cut < hi and 0 < a <= b and independent >= 0):
        raise ValueError("require positive ordered bounds/windows")

    def integrand(x):
        likelihood = expm1(-a*x)/expm1(-b*x)
        return likelihood * (-expm1(-independent*x) if independent else 1) / x

    def direct(start, stop):
        # Split decades to avoid losing the lower tail in ordinary coordinates.
        values = []
        while start < stop:
            end = min(10*start, stop)
            values.append(quad(integrand, start, end, epsabs=1e-12, epsrel=1e-12)[0])
            start = end
        return sum(values)

    def midpoint(start, stop, n=2**18):
        dx = (log(stop) - log(start)) / n
        r = np.exp(log(start) + (np.arange(n)+0.5)*dx)
        p = (1-np.exp(-a*r))/(1-np.exp(-b*r))
        if independent:
            p *= 1-np.exp(-independent*r)
        return p.sum()*dx

    below, above = direct(lo, cut), direct(cut, hi)
    check = midpoint(lo, cut) / midpoint(lo, hi)
    return below/(below+above), check


def main():
    path = Path("results/audit/early_life.csv")
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("w", encoding="utf8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["model", "early", "allowed", "second_window", "low", "high",
                    "cut", "posterior_direct", "posterior_loggrid"])
        for label, a, b, extra in [("Optimistic", .2, 3., 0.),
                                    ("Conservative", .8, .9, 0.),
                                    ("Hypothetical", .01, 3., 0.),
                                    ("Independent", .2, 3., .5)]:
            p, q = posterior_below(a, b, .001, 1000, 1, extra)
            if abs(p-q) > 1e-9:
                raise ArithmeticError(f"quadrature disagreement for {label}")
            w.writerow([label,a,b,extra,.001,1000,1,f"{p:.10f}",f"{q:.10f}"])


if __name__ == "__main__":
    main()
