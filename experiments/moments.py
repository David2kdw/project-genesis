"""Separate three-bit moment calculation and an exploratory search for sign reversal."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import sympy as sp
from scipy.stats import qmc

from genesis.records import Register, Rule

from .common import table


def accuracy(x, high, low, u, q, e):
    """Eliminated stationary equations for three signs and majority readout.

    Setting high=low=1 switches from proportional to uniform writing.
    """
    r = 1-2*q

    def sign(p):
        return (1-2*e)*(2*p*high/(low+(high-low)*p)-1)

    zg, zb = sign(u+(1-u)*x), sign(u*(1-x))
    k, l = (zg+zb)/2, (zg-zb)/2
    den = 1+l/2-l*l/2
    b1 = k*(1+l*(1+r)/2)/den
    b0 = l*(1+l)/2/den
    c1 = r*(k*b1+l*(1+r-r*r)/2)/(1-r*l/2)
    c0 = r*k*b0/(1-r*l/2)
    d1, d0 = (1+r+r*r-c1)/2, -c0/2
    return (1+(r*k*d1+d0)/(1-r*l*d1))/2


def screen(name, high, low, u, q, e):
    def v(x):
        return accuracy(x, high, low, u, q, e)

    def score(x):
        return v(x)-u-(high-low)*u*(1-u)*x/(low+(high-low)*u)

    lo, hi = np.zeros_like(u), np.ones_like(u)
    for _ in range(42):
        mid = .5*(lo+hi)
        keep = score(mid)>0
        lo = np.where(keep, mid, lo)
        hi = np.where(keep, hi, mid)
    x = (lo+hi)/2
    derivative = (v(x+1e-6)-v(x-1e-6))/2e-6
    interior = (x>1e-4) & (x<.99999) & (score(0)>0.)
    candidate = (derivative>1e-6) & interior
    return dict(design=name, screened=len(u), interior=interior.sum(),
                candidates=candidate.sum(), largest_slope=derivative[interior].max())


def rational_certificate():
    """Check the direction of a genuine reversal with exact rational polynomials."""
    x, a, b, h, t = sp.symbols("x a b h t")
    r = sp.Rational(49,50)
    u = sp.Rational(16,25)
    k, l = r*(1-x)*(2*u-1), r*x
    m = ((1+r+r**2)*a-t)/2
    eq = [a-r*(k+l*m), b-k*a-l*(1+h)/2, h-k*r*a-l*(1+2*b-h)/2,
          t-r*(k*b+l*((1+r-r**2)*a+t)/2)]
    mat,y = sp.linear_eq_to_matrix(eq,a,b,h,t)
    sol = next(iter(sp.linsolve((mat,y),a,b,h,t)))
    v = sp.cancel(((1+m)/2).subs(dict(zip((a,b,h,t),sol))))
    y1 = sp.Rational(4,25)+sp.Rational(97,50)*(u+(1-u)*x)
    y0 = sp.Rational(4,25)+sp.Rational(97,50)*(u-u*x)
    gradient = sp.cancel(v*(1-u)/y1-(1-v)*u/y0)
    left, right = sp.Rational(17,100), sp.Rational(171,1000)
    rows = []
    for label, expr in [("determinant",mat.det()), ("gradient",gradient), ("v_prime",v.diff(x))]:
        n,d = sp.fraction(sp.cancel(expr))
        pn,pd = sp.Poly(n,x),sp.Poly(d,x)
        roots = int(pn.count_roots(0,1))
        short = int(pn.count_roots(0,right))
        poles = int(pd.count_roots(0,1))
        signs = [int(sp.sign(expr.subs(x,z))) for z in (0,left,right,1)]
        wanted = {"determinant":(0,0,[1,1,1,1]), "gradient":(1,1,[1,1,-1,-1]),
                  "v_prime":(1,0,[1,1,1,-1])}
        if poles or (roots,short,signs) != wanted[label]:
            raise ArithmeticError("rational sign certificate failed")
        rows.append(dict(quantity=label,poles=poles,roots_0_1=roots,roots_0_0171=short,
                         at_0=signs[0],at_017=signs[1],at_0171=signs[2],at_1=signs[3]))
    return rows


def main():
    out=Path("results/records")
    for write in ["uniform","output"]:
        model=Register(Rule(depth=3,write=write,switch=.01))
        for x in np.linspace(0.,1.,21):
            h,l = (1.,1.) if write=="uniform" else (2.1,.16)
            v = accuracy(x,h,l,.64,.01,.01)
            if abs(v-model.profile(x).accuracy)>1e-10:
                raise ArithmeticError("register and moments disagree")
    table(out/"certificate.csv",rational_certificate())
    grid=np.meshgrid([1.1,1.25,1.5,2,2.5,3,4,5,8,10,20],[1],np.arange(.52,.96,.02),
                     [.0001,.0005,.001,.002,.005,.01,.015,.02,.03,.04,.05,.06,.08,.1,.12,.15,.2,.25,.3,.35],
                     [0,.005,.01,.025,.05,.075,.10,.15,.2,.25,.3,.4],indexing="ij")
    rows=[screen("grid",*[x.ravel() for x in grid])]
    p=qmc.Sobol(4,scramble=True,rng=np.random.default_rng(40312)).random_base2(17)
    rows.append(screen("sobol",1+10**(-2+6*p[:,0]),np.ones(len(p)),.5+.4999*p[:,1],
                       10**(-5+np.log10(49990)*p[:,2]),.4999*p[:,3]**3))
    table(out/"search.csv",rows)


if __name__=="__main__":
    main()
