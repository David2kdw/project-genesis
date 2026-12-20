"""Independent exact calculations on two attached triangles and the pentagon."""
from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb

from .ages import OUT
from .common import table

# Oriented edges, static weights, signed coefficients of one arbitrary circulation.
EXAMPLES = {
    "endpoint": ([(0,1),(0,2),(2,3),(3,0)], [1,0,0,0], [0,1,1,1]),
    "interior": ([(0,2),(2,1),(2,3),(3,4),(4,2)], [1,1,0,0,0], [0,0,1,1,1]),
    "ring": ([(0,3),(3,2),(2,1),(0,4),(4,1)], [F(2,5)]*3+[F(3,5)]*2, [1,1,1,-1,-1]),
}


def parabola(name, h):
    """Variance for fixed flow and the one loop coefficient by independent vertex sums."""
    edges,f,c = EXAMPLES[name]
    a = b = d = F(0)
    # Conditional second moment of the signed error at each vertex is
    # squared conditional mean coefficient plus variance from independent ages.
    for i,(start,stop) in enumerate(edges):
        v = F(1,8)+2*F(1-h[i]**2,4)
        a += c[i]*c[i]*v
        b += c[i]*f[i]*v
        d += f[i]*f[i]*v
    for site in range(len(edges)):
        x = y = F(0)
        for j,(start,stop) in enumerate(edges):
            p = F(1+h[j],2)*((site==stop)-(site==start))
            x += p*c[j]
            y += p*f[j]
        a += x*x
        b += x*y
        d += y*y
    return a,b,d


def noisy(name, conf):
    m = len(EXAMPLES[name][0])
    total = naive = F(0)
    for r in product((-1,1), repeat=m):
        a,b,d = parabola(name,[conf*t for t in r])
        A,B,_ = parabola(name,r)
        total += b*b/a
        naive += 2*b*B/A-a*(B/A)**2
    return total/2**m,naive/2**m


def erasure_coefficients(name):
    """Expected gain as a polynomial in probability of observing a correct time."""
    m = len(EXAMPLES[name][0])
    coeff = Counter()
    for mask in product((-1,0,1), repeat=m):
        k = sum(x!=0 for x in mask)
        a,b,_ = parabola(name,mask)
        for j in range(m-k+1):
            coeff[k+j] += b*b/a/2**k * (-1)**j * comb(m-k,j)
    return [coeff[i] for i in range(m+1)]


def polynomial(coeff,x):
    return sum(c*x**i for i,c in enumerate(coeff))


def small(name):
    m = len(EXAMPLES[name][0])
    a,b,_ = parabola(name,[0]*m)
    assert b==0
    v2 = v4 = F(0)
    for mask in product((-1,1),repeat=m):
        u,v,_ = parabola(name,mask)
        U,V,_ = parabola(name,[-x for x in mask])
        assert u==U
        b1 = (v-V)/2
        b2 = (v+V)/2
        v2 += b1**2/a
        v4 += b2**2/a - b1**2*(u-a)/a**2
    return v2/2**m,v4/2**m


def summary():
    # For wrong tags with p=1/4 the mutual information in bits is (3/4)log2(3)-1
    # which lies below 19/100 since 3^75<2^119.
    assert 3**75 < 2**119
    for name in EXAMPLES:
        coeff = erasure_coefficients(name)
        weak2,weak4 = small(name)
        opt,trust = noisy(name,F(1,2))
        known,_ = noisy(name,1)
        blank = polynomial(coeff,F(1,4))
        upper = polynomial(coeff,F(19,100))
        assert known==sum(coeff) and upper<opt<blank
        yield dict(graph=name, exact_gain=known, bsc_weak2=weak2, bsc_weak4=weak4,
                   erase_coeff=" ".join(map(str,coeff)), noisy_gain=opt, trust_gain=trust,
                   erase_quarter=blank, erase_at_19pct=upper)


if __name__=="__main__":
    data = list(summary())
    for row in data:
        print(row)
    table(OUT/"tags_exact.csv",data)
