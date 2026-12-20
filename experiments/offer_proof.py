"""Global extinction certificate for colliding offers (F4). Exact rational arithmetic."""
from __future__ import annotations

from itertools import product
from math import comb

from sympy import Poly, Rational as Q, cancel, symbols

from .common import table
from .mark_forks import OUT

U, R, D, Y = symbols("mu r theta y")
A, B, H, J = (Q(x) for x in (".836", ".342", ".70965", ".228285"))
K = Q(".23")
V = 1-2*U
S = (1-A)/H
ALPHA = B+S*J
G = 1-V*V*A
W = V*V*B*H+G*J
R0 = S/ALPHA
R2W = S*G/ALPHA
LOWER, UPPER = Q(28,5), Q(31,5)


def signed_reduce(expr):
    """Multiply by W and reduce with W R^2 = S G / ALPHA."""
    p = Poly(expr, R)
    if p.degree()>3:
        raise ArithmeticError("unexpected degree")
    return W*(p.nth(0)+R*p.nth(1))+R2W*(p.nth(2)+R*p.nth(3))


def signs(x_plus, x_minus):
    # y is the probability of positive reader times mark, resolving blanks
    # symmetrically. Theta is the fraction of critical local retention.
    t = 2*Y-1
    total = A+B*t
    home = D*R*(H+J*t)  # v times the mean reservation rate
    pool = V*total-home  # v times the mean pooled rate
    score = bound = 0
    for x, y, z in [(x_plus, 1, Y), (x_minus, -1, 1-Y)]:
        # W R times the score, and W R v^2 times the collision correction.
        score += z*(R*W*(1+ALPHA*y)+D*x*(S*H+W*S*y))
        surplus = V*(A+B*y)-D*R*(H+J*y)
        benefit = V*(ALPHA*R+D*S*x)*W*(V-home)
        loss = (W*R+V*V*S*H*D*x)*pool/2
        bound += z*surplus*(benefit-loss)
    deficit = R*W*S*(H+J*t)*(1-D*D)
    target = deficit+K*(1-total)*score
    for name, endpoint in [("zero",V), ("lower",V-home), ("upper",V+pool-home)]:
        yield name, signed_reduce(V*endpoint*target-bound)


def coefficients(expr, variables, degree):
    """Tensor Bernstein conversion on mu in [0,.02] and other axes in [0,1]."""
    p = Poly(expr.subs(U, U/50), *variables)
    if any(d > n for d,n in zip(p.degree_list(), degree)):
        raise ArithmeticError("insufficient Bernstein degree")
    coeff = p.as_dict()
    keys = list(product(*(range(d+1) for d in degree)))
    for dim, n in enumerate(degree):
        scale = [[Q(comb(i,j),comb(n,j)) for j in range(i+1)] for i in range(n+1)]
        coeff = {index:sum(factor*coeff.get(index[:dim]+(k,)+index[dim+1:],0)
                           for k,factor in enumerate(scale[index[dim]])) for index in keys}
    return coeff


def auxiliary():
    lo,hi = R0+LOWER*U, R0+UPPER*U
    for name,p in (
        ("r_lower", R2W-lo*lo*W), ("r_upper", hi*hi*W-R2W),
        ("positive_score", (1-ALPHA)*lo*W-S*(H-W))
    ):
        c = coefficients(cancel(p/U), [U], [3])
        if min(c.values())<=0:
            raise ArithmeticError(name)
        yield dict(test=name, count=len(c), minimum=str(min(c.values())))


def margins():
    for xp,xm in product([1,-1], repeat=2):
        for label, expr in signs(xp, xm):
            for slope in (LOWER, UPPER):
                p = expr.subs(R, R0+slope*U)
                c = coefficients(p, [U,D,Y], [8,3,10])
                lo0 = min(val for key,val in c.items() if key[0]==0)
                lo1 = min(val for key,val in c.items() if key[0]>0)
                if lo0<0 or lo1<=0:
                    raise ArithmeticError((xp,xm,label,slope,lo0,lo1))
                yield dict(x_plus=xp,x_minus=xm,endpoint=label,slope=str(slope),
                           count=len(c),zero_count=sum(v==0 for v in c.values()),
                           min_at_zero=str(lo0),min_positive=str(lo1),decimal=float(lo1))


if __name__ == "__main__":
    table(OUT/"auxiliary.csv",auxiliary())
    table(OUT/"margins.csv",margins())
