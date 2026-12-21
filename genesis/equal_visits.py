"""Equal-length Bernoulli-mixture visits with a certified visibility floor.

All computations below operate on rational inputs with Python integers, not
on estimated probabilities. See docs/theory/equal-visits.md for the model.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as Q
from math import comb, isqrt, lcm

from .finite import integer


def bounds(e,b):
    e,b = Q(e),Q(b)
    if not 0<e<b<=1:
        raise ValueError("need 0 < floor < ceiling <= 1")
    return e,b


def _cheb(n,x):
    """Pair of consecutive T_n values in logarithmically many operations."""
    if not n:
        return Q(1),x
    a,b = _cheb(n//2,x)
    y = 2*a*b-x
    return (y,2*b*b-1) if n%2 else (2*a*a-1,y)


def ambiguity(k,e,b=1):
    """Maximum separation of zero proportions under k matched moments."""
    e,b = bounds(e,b)
    k = integer(k,"degree")
    return 2/(1+_cheb(k,(e+b)/(b-e))[0])


def pair_tv(m,k,b):
    """Upper bound on single-count total variation, given k matched moments."""
    m = integer(m,"visits")
    k = integer(k,"degree",1,m)
    b = Q(b)
    if not 0<b<=1:
        raise ValueError("invalid endpoint")
    if k==m:
        return Q(0)
    r = 2*b*(m-k-1)/(k+2)
    return min(Q(1),comb(m,k+1)*(2*b)**(k+1)/(1-r)) if r<1 else Q(1)


def bernoulli_lower(n):
    n = integer(n,"fields")
    r = isqrt(n)
    if r*r<n:
        r+=1
    return Q(1,4*(r+1)**2)


def _homogeneous(k,E,B,D):
    """(B-E)^k (1+t)^k T_k((B+E+(B+E-2D)t)/((B-E)(1+t)))."""
    a = [1]
    s,u,w = B+E,B+E-2*D,(B-E)**2
    p = [s,u]
    for i in range(1,k):
        c = [0]*(i+2)
        for j,y in enumerate(p):
            c[j]+=2*s*y
            c[j+1]+=2*u*y
        for j,y in enumerate(a):
            c[j]-=w*y
            c[j+1]-=2*w*y
            c[j+2]-=w*y
        a,p = p,c
    return p


def _full(k,E,D):
    """Same coefficients when b=1, streamed in reverse Taylor order."""
    # B_j = D^(k-j) [z^j] F(E/D+z), F(y)=sum_r C(2k,2r)y^r.
    v,w = 1,0
    for j in range(k,-1,-1):
        yield j,v
        if not j:
            break
        num = (2*E*(D-E)*(j+1)*j*w + j*(2*(j-1)*(D-2*E)+D+(4*k-3)*E)*v)
        y,res = divmod(num,(k-j+1)*(2*(k-j)+1))
        if res:
            raise ArithmeticError("nonintegral Taylor recurrence")
        v,w = y,v


def _scaled(k,e,b):
    """Yields (j, |coefficient|) followed by the common scale as j=-1."""
    D = lcm(e.denominator,b.denominator)
    E,B = int(e*D),int(b*D)
    if b==1:
        f = (D-E)**k
        for j,x in _full(k,E,D):
            yield j,x*f
            if j:
                f //= (D-E)
    else:
        for j,z in enumerate(_homogeneous(k,E,B,D)):
            yield j,abs(z)
    yield -1,(B-E)**k


def scores(m,k,e,b=1):
    """Zero-mass score at counts j=0,...,k. Use zero at all larger counts."""
    m = integer(m,"visits")
    k = integer(k,"degree",1,m)
    e,b = bounds(e,b)
    v = dict(_scaled(k,e,b))
    den = v[0]+v[-1]
    return tuple(Q((1-2*(j%2))*v[j],comb(m,j)*den) for j in range(k+1))


@dataclass(frozen=True, slots=True)
class Candidate:
    name: str
    degree: int
    endpoint: Q
    bias: Q
    variance: Q  # bound for one field

    def upper(self,n):
        """Worst risk upper bound and weight on the score after shrinkage."""
        n = integer(n,"fields")
        c = Q(1,2)-self.bias
        v = self.variance/n
        t = min(Q(1),c/(2*(v+c*c))) if c>0 else Q(0)
        return (Q(1,2)-c*t)**2+t*t*v,t


def tail_factor(m,k,e,b):
    """Upper bound on max(1, (1-u)^(m-k) |T_k| over u>b).

    The transformed Chebyshev factor can be large if e is close to b.
    First try T_k(x) <= (2x)^k. Otherwise bracket the unique interior
    maximum when present, by its derivative, then bound the two factors
    separately. All choices of bracket width give valid upper bounds.
    """
    if b==1:
        return Q(1)
    if 2*k*k*(1-b)<=(m-k)*(b-e):
        return Q(1)
    x = max(b,(k+(m-k)*(b+e)/2)/m)
    if (1-x)**(m-k)*(2*(2*x-b-e)/(b-e))**k<=1:
        return Q(1)
    l,r = b,Q(1)
    for _ in range(24):
        u = (l+r)/2
        z = (2*u-b-e)/(b-e)
        a,d = _cheb(k,z)
        # (z^2-1) T_k'(z) = k (T_{k+1}(z)-z T_k(z)).
        if 2*k*(d-z*a)*(1-u)>(m-k)*(b-e)*(z*z-1)*a:
            l = u
        else:
            r = u
    value = (1-l)**(m-k)*_cheb(k,(2*r-b-e)/(b-e))[0]
    if value<=1:
        return Q(1)
    # Retain a short rational upper approximation in the risk search.
    h = 1<<160
    return Q(-(-value.numerator*h//value.denominator),h)


def polynomial(m,k,e,b=1):
    """A rational bias and variance certificate without materializing all scores."""
    m = integer(m,"visits")
    k = integer(k,"degree",1,m)
    e,b = bounds(e,b)
    if b!=1 and (2*k>m or m*b<k):
        raise ValueError("tail certificate requires k<=m/2 and b>=k/m")
    if b==1:
        idx = k
        choose = comb(m,k)
    else:
        idx = 0
        choose = 1
    extremes = [(0,1),(0,1)]
    for j,x in _scaled(k,e,b):
        if j<0:
            scale = x
            break
        if not j:
            constant = x
        if j==idx+1:
            choose = choose*(m-idx)//j
        elif j==idx-1:
            choose = choose*idx//(m-j)
        elif j!=idx:
            raise ArithmeticError("bad coefficient order")
        idx = j
        top,bot = extremes[j%2]
        if x*bot>top*choose:
            extremes[j%2] = x,choose
    width = sum(Q(x,y) for x,y in extremes)/(scale+constant)
    bias = Q(scale,scale+constant)*tail_factor(m,k,e,b)
    return Candidate("polynomial",k,b,bias,width**2/4)


def ever(m,e):
    """Center the zero-report proportion by subtracting (1-e)^m / 2."""
    m = integer(m,"visits")
    e,_ = bounds(e,1)
    return Candidate("ever",0,Q(1),(1-e)**m/2,Q(1,4))


def estimate(histogram,e,rule: Candidate):
    """Project an eligible-fraction estimate. Input includes the zero count."""
    cells = [integer(x,"frequency",0) for x in histogram]
    n = integer(sum(cells),"fields")
    m = integer(len(cells)-1,"visits")
    if rule.name=="ever":
        base = ever(m,e)
        z = Q(cells[0],n)-base.bias
    elif rule.name=="polynomial":
        base = polynomial(m,rule.degree,e,rule.endpoint)
        z = sum(c*x for c,x in zip(cells,scores(m,rule.degree,e,rule.endpoint)))/n
    else:
        raise ValueError("unknown rule")
    if base!=rule:
        raise ValueError("certificate does not match model")
    _,t = rule.upper(n)
    return min(Q(1),max(Q(0),Q(1,2)+t*(Q(1,2)-z)))


def raw_variance_lower(m,e):
    """Lower bound for one *unprojected*, full-degree score at U=1/2."""
    m = integer(m,"visits",2)
    e,_ = bounds(e,1)
    if e>Q(1,2):
        raise ValueError("this example requires floor<=1/2")
    mid = m//2
    for j,x in _scaled(m,e,Q(1)):
        if j==mid:
            left = Q(x,comb(m,mid))
        if j==mid+1:
            right = Q(x,comb(m,mid+1))
        if not j:
            constant = x
        if j<0:
            den = constant+x
    return Q(comb(m,mid)*comb(m,mid+1),4**m)*((left+right)/den)**2
