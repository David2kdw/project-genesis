"""F4. Exact Bernstein certificates on an entire two-parameter controller family."""
from __future__ import annotations

from functools import lru_cache
from math import comb
from itertools import product

from sympy import Poly, Rational as Q, cancel, symbols

from .common import table
from .formation import OUT

X, T, U = symbols("lambda t mu")
A, B, H1, J1 = Q(836,1000), Q(342,1000), Q(70965,100000), Q(228285,10**6)
T0 = (1-A)/B


@lru_cache(maxsize=1)
def equations():
    v = 1-2*U
    h, j = H1*X, J1*X
    m, l = A-h, B-j
    G = cancel(j*m+l*(1-h))
    H, N = h+j*T, m+l*T
    C = v*T*G+(1-v)*N
    E = v*v*T*G+(1-v*v)*N
    W = h*v*G+j*C
    den = C*(v*v*h*G+j*E)+E*G
    F = (v**3*W*G-C*C)*den+v*C*(v*G-W)*(v*v*G+l*(1-v*v))*(C*T+v*v*H*G)
    Z = T*E-v*v*H*(v*v*h*G+j*E)
    return F,Z


def grid(expr, left=0, right=1):
    """Exact tensor Bernstein coefficients for [left,right] times [0,1/50]."""
    p = Poly(cancel(expr.subs({X:left+(right-left)*X,U:U/50})), X,U)
    dg, du = p.degree_list()
    terms = p.as_dict()
    for i, j in product(range(dg+1), range(du+1)):
        yield sum(Q(comb(i,r),comb(dg,r))*Q(comb(j,s),comb(du,s))*term
                  for (r,s), term in terms.items() if r <= i and s <= j)


def certify(name, expr, left=0, right=1, allow_zero=False):
    coeff = list(grid(expr, left, right))
    lower = min(coeff)
    if lower < 0 or (lower == 0 and not allow_zero):
        raise ArithmeticError(name)
    return dict(claim=name, x0=str(left), x1=str(right), n_terms=len(coeff),
                exact_lower=str(lower), numeric_lower=float(lower))


def rows():
    F,Z = equations()
    # Transform the x and t axes first. Entries remain polynomials in u.
    p = Poly(F.subs(T,T0+(1-T0)*T),X,T,U)
    if p.degree_list() != (5,4,7):
        raise ArithmeticError("unexpected polynomial order")
    series = p.as_dict()
    def coeff(i,j):
        return sum(a*U**k*Q(comb(i,r),comb(5,r))*Q(comb(j,s),comb(4,s))
                   for (r,s,k),a in series.items() if r<=i and s<=j)
    R = [[coeff(i,j) for j in range(5)] for i in range(6)]
    for j in range(5):
        yield certify(f"negative_row0_{j}",cancel(-R[0][j]/U))
    for i in range(1,6):
        yield certify(f"positive_at_min_{i}",R[i][0])
        yield certify(f"negative_at_max_{i}",cancel(-R[i][4]/U))
        for j in range(4):
            diff = R[i][j+1]*R[0][j]-R[i][j]*R[0][j+1]
            yield certify(f"decreasing_{i}_{j}",cancel(diff/U))
    # Positive separation of the high-tilt solution from the balanced one.
    mid = Q(954,1000)-Q(19,2)*U
    cut = Q(585,1000)
    yield certify("test_F",F.subs(T,mid),cut)
    yield certify("test_Z",Z.subs(T,mid),cut)
    yield certify("minimum_below_20", F.subs({T:T0,X:Q(1,5)}))
    yield certify("balanced_above_cut",Z.subs({T:T0,X:cut}))
    yield certify("balanced_below_75",-Z.subs({T:T0,X:Q(3,4)}))
    v = 1-2*U
    E0 = T0+(1-v*v)/(v*v*B)
    C0 = T0+(1-v)/(v*B)
    gap = C0*C0*(H1+J1*E0)*(H1+J1*T0)-T0*E0*(H1+J1*C0)**2
    yield certify("positive_normalization_gap",cancel(gap*v**4/U**2))
    yield certify("F_decreases_in_error",-F.subs(T,T0).diff(U),0,Q(1,5))
    yield certify("F_increases_in_local",F.subs(T,T0).diff(X),0,Q(1,5))


def series_coefficients():
    p = cancel(equations()[0].subs(T,T0))
    def at(expr):
        return expr.subs({X:0,U:0})
    if at(p)!=0 or at(p.diff(X)) <= 0:
        raise ArithmeticError("invalid unperturbed root")
    slope = -at(p.diff(U))/at(p.diff(X))
    second = -at(p.diff(U,2)+2*slope*p.diff(U,X)+slope**2*p.diff(X,2))/(2*at(p.diff(X)))
    return slope, second


def brackets():
    f,z = equations()
    slope, second = series_coefficients()
    scale = 10**14
    for numerator in (1,10,100,300,1000,3000,5000,10000,15000,20000):
        u = Q(numerator,10**6)
        pol = Poly(cancel(f.subs({T:T0,U:u})),X)
        a, b = 0, scale
        while b-a>1:
            mid = (a+b)//2
            if pol.eval(Q(mid,scale))>0:
                b = mid
            else:
                a = mid
        if not pol.eval(Q(a,scale)) < 0 < pol.eval(Q(b,scale)):
            raise ArithmeticError("threshold did not straddle")
        # At T0, N/G = 1/B, so the positive common G can be removed.
        factor = B + (A*J1-J1-B*H1)*X
        zero = Poly(cancel(z.subs({T:T0,U:u})/factor),X)
        sq = -zero.nth(0)/zero.nth(2)
        if not (zero.degree()==2 and zero.nth(1)==0 and sq>0):
            raise ArithmeticError("invalid balanced boundary")
        yield dict(error=float(u), minimum_low_num=a, minimum_high_num=b, denom=scale,
                   minimum=float(Q(a+b,2*scale)), linear=float(slope*u),
                   quadratic=float(slope*u+second*u*u), balanced_squared=str(sq),
                   balanced=float(sq)**.5, first_exact=str(slope), second_exact=str(second))


if __name__ == "__main__":
    table(OUT/"bernstein.csv",rows())
    table(OUT/"boundaries.csv",brackets())
