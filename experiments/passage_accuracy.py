"""Frequency truncation and periodization error diagnostics for fixed meshes.

The inequalities refer to exact arithmetic on the finite chain. Last-frequency
transforms here use ordinary floating point. Space and radius errors remain.
"""
from __future__ import annotations

from math import exp,expm1,log,pi

import numpy as np

from .common import read,table
from .critical_plan import OUT
from .passage_chain import transform


def bounds(lam,R,mesh,period,terms,times,shift=.75):
    w = 2*pi/period
    z = np.asarray([shift+1j*terms*w])
    full,center = transform(z,lam,R,mesh)
    for key,cut,v in (("high",R,full[0]),("center",0,center[0])):
        a = 2./mesh*(lam-cut*cut)
        l = .5*mesh**2*(a/expm1(a) if a else 1.)
        p = abs(v)
        # Continuous decreasing envelope summed above terms by integration.
        C = l/w
        if not 0<p<=1.:
            raise ArithmeticError("coefficient underflow or overflow")
        integral = p*(1.+log(C/(terms*p))) if C>terms*p else C/terms
        for t in times:
            yield dict(start=key,mesh=mesh,radius=R,period=period,terms=terms,t=t,
                       p=p,coefficient=C,tail=exp(shift*t)/pi*integral,
                       images=1./expm1(shift*period))


def main():
    t = read("configs/critical_graphs.json")["units"]
    data = []
    for m,R,L,n in ((60,24,32.,512),(180,40,32.,768),(360,64,36.,1152)):
        data.extend(bounds(0.,R,m,L,n,t))
    table(OUT/"inversion.csv",data)


if __name__=="__main__":
    main()
