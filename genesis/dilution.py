"""Static reach with one finite sending period per site and no renewal."""
from __future__ import annotations

from dataclasses import dataclass
from math import comb
from fractions import Fraction
from functools import lru_cache

import numpy as np

from .finite import integer


@dataclass(frozen=True)
class Chain:
    """C4c. A chain with an optional range increase and two gateways per block."""
    scale:int
    epsilon:float=.2

    def __post_init__(self):
        integer(self.scale,"scale",2)
        if not 0<self.epsilon<=.2:
            raise ValueError("require 0 < epsilon <= .2")

    @property
    def dimensions(self):
        s = int(self.scale)
        return s,s**4,s**2,s**3  # blocks, clique count per block, side count, attempts

    @property
    def size(self):
        b,k,_,_ = self.dimensions
        return b*(k+2)

    def positions(self):
        b,k,l,_ = self.dimensions
        if self.size>10**6:
            raise ValueError("use contracted() for a chain larger than a million sites")
        e = self.epsilon
        gate = 1+e/2
        side = np.linspace(1.375*e,1.625*e,l)
        center = np.linspace(-e/8,e/8,k-2*l)
        block = np.r_[-gate,-side[::-1],center,side,gate]
        x = (np.arange(b)[:,None]*(2*gate+.9)+block).ravel()
        if not (np.diff(x)>0).all():
            raise ArithmeticError("insufficient precision to separate generated locations")
        return np.column_stack([x,np.zeros((len(x),2))])

    def core_failure(self):
        """All-core union bound, as a rational upper value."""
        b,k,_,m = self.dimensions
        if k<=256:
            tail = sum(comb(k,j)*_negative_exp(Fraction(m*j*(k-j),k+1))[1]
                       for j in range(1,1+k//2))
            answer = Fraction(2*b*tail,S)
        else:
            rho = k*_negative_exp(Fraction(m*k,2*(k+1)))[1]
            answer = Fraction(2*b*rho,S-rho) if rho < S else Fraction(1)
        return min(Fraction(1),answer)

    def contracted(self,policy):
        """Directed-chain calculation with rational bounds and directed rounding.

        Choices: short, long, preserve (long with old per-link rate), ignore
        (long ignoring the new targets). The displayed interval accounts for
        possible failure of strong core connectivity.
        """
        if policy not in {"short","long","preserve","ignore"}:
            raise ValueError("unknown range policy")
        b,k,l,m = self.dimensions
        targets = k-l if policy in ("long","preserve") else l
        divisor = k-l if policy=="long" else l
        lane = Fraction(m,divisor+1)
        link = _available(lane)
        middle = k+1 if policy=="long" else k-1
        inward = _available(m*(Fraction(l,k)+Fraction(targets-l,middle)))
        outward = _available(lane*targets)
        end_out = _available(Fraction(m*targets,divisor))
        # Reflection makes the sum of all backwards terms equal to the
        # forward sum. Use exact mass counts, scaling probabilities by S.
        fw = [outward,inward,link]*b
        fw[0] = end_out
        def value(side):
            rounding = (S-1)*side
            start = total = S
            for p,w in zip(fw,[k,1,1]*b):
                start = w*S + (p[side]*start+rounding)//S
                total += w*(2*start-w*S)
            return Fraction(total,S*self.size**2)

        fw.pop()  # no outgoing cross link at the final block
        failure = self.core_failure()
        lower = value(0)*(1-failure)
        upper = value(1)
        if not 0<=lower<=upper<=1:
            raise ArithmeticError("invalid probability bounds")
        return dict(scale=self.scale,sites=self.size,policy=policy,budget=m,
                    gateway_to_gateway=link[0]/S,core_to_gate=inward[0]/S,
                    gate_to_core=outward[0]/S,core_failure_bound=float(failure),
                    lower=_round_out(lower,0),upper=_round_out(upper,1))


S = 10**120


@lru_cache(maxsize=2048)
def _negative_exp(x):
    """Outward bounds on exp(-x) times 10^120 for nonnegative rationals."""
    if not isinstance(x,Fraction) or x<0:
        raise ValueError("expected nonnegative rational exponent")
    if x>=400:
        return 0,1
    z = x/4096
    term = total = Fraction(1)
    for j in range(1,71):
        term *= -z/j
        total += term
    # The partial sum through term 70 is high, through 71 low.
    lo = int((total-term*z/71)*S)
    hi = -((-total.numerator*S)//total.denominator)
    for _ in range(12):
        lo = (lo*lo)//S
        hi = min(S,(hi*hi+S-1)//S)
    return lo,hi


def _available(x):
    a,b = _negative_exp(x)
    return S-b,S-a


def _round_out(p,high):
    q = (p.numerator*10**12+high*(p.denominator-1))//p.denominator
    return f"{q//10**12}.{q%10**12:012d}"

def directed_reach(n,edges):
    """All-root accessible-pair count by a separate dense closure for small graphs."""
    n = integer(n,"sites",1,1024)
    a = np.eye(n,dtype=bool)
    for i,j in edges:
        a[integer(i,"source",0,n-1),integer(j,"target",0,n-1)] = True
    for k in range(n):
        a |= a[:,k,None]&a[None,k,:]
    return int(a.sum())
