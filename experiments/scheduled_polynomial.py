"""H4k. Find witnesses by floating-point collocation in the rational chart.

This stage need not be trusted. Run tools/check_scheduled.py independently.
"""
from __future__ import annotations

import json

import numpy as np
from numpy.polynomial import chebyshev
from scipy.linalg import solve

from .scheduled_plan import OUT
from tools.check_scheduled import DEN, UNIT, schedule


CELLS = {
    "once_equal": 36,
    "once_four": 96,
    "again_zero": 0,
    "again_fifth": 18,
    "again_equal": 52,
    "again_four": 125,
}


def candidate(b,r,jmax,n=256):
    """Rows are ascending powers of exp(-r*s), columns T_k(y)."""
    y = np.cos(np.pi*np.arange(n)/n)
    u,v = (1-y*y)**2,1+y*y
    h,g = 8*v**3,4*u*v**2
    w = v*u**2
    a = u*(-4*y*(1-y*y)*v-2*y*u)-16*y**2*v**2
    # Basis enforces a zero at y=-1. Rescale for derivative conditioning.
    t = chebyshev.chebvander(y,n)
    k = np.arange(1,n+1)
    pol = np.eye(n+1)[:,1:]
    pol[0] = -np.power(-1.,k)
    pol /= k*k
    d = t[:,:-1] @ chebyshev.chebder(pol)
    d2 = t[:,:-2] @ chebyshev.chebder(pol,2)
    mass = h[:,None]*(t @ pol)
    drift = g[:,None]*d
    matrix = b*drift-w[:,None]*d2-a[:,None]*d
    rhs = h
    result = []
    for j in range(jmax+1):
        x = solve(matrix+(j*r)*mass,rhs)
        c = [0]+[round(float(u)*DEN) for u in x/(k*k)]
        c[0] = sum(c[1::2])-sum(c[2::2])
        result.append(c)
        rhs = b*(drift @ x)
    return result


def main():
    saved = {}
    for key,length in CELLS.items():
        b,r,*_ = schedule(*key.split("_"))
        saved[key] = candidate(b.l/UNIT,r.l/UNIT,length)
    (OUT/"polynomials.json").write_text(json.dumps(saved,indent=None,separators=(",",":\n"))+"\n")


if __name__=="__main__":
    main()
