"""Exact continuous finite reserve control in the two-innovation lattice family.

See docs/theory/control.md. All parameters and reported values use rationals.
The sequence of marginal level endpoints is stored over a shared denominator.
"""
from __future__ import annotations

from bisect import bisect_left
from fractions import Fraction as Q
from itertools import count

from .finite import integer


def _clipped(levels,unit,cap,num,den,k):
    """Check every active inequality. Endpoints scaled by 'unit'."""
    if levels[0]!=unit or levels[-1]!=cap:
        return False
    prev = 0
    for j,z in enumerate(levels):
        if z<prev:
            return False
        nxt = levels[j+1] if j+1<len(levels) else cap
        y = (nxt+(levels[j-k] if j>=k else 0))*den
        if z*num!=max(unit*num,min(cap*num,y)):
            return False
        prev = z
    # Beyond the first cap the RHS only increases.
    return True


def _lengths(lam,k,cap,max_index):
    if cap==1:
        return [1],1
    num,den = lam.as_integer_ratio()
    u,v = cap.as_integer_ratio()
    # For m ending the flat stretch at 1, affine coefficients in L_{m+1}.
    # Store den**j times the coefficients to avoid accumulating fractions.
    systems = [([0],[1]) for _ in range(k)]
    stride = den**(k+1)
    power = 1
    for n in count(1):
        if n>max_index:
            raise ArithmeticError("marginal index limit exceeded, increase max_index")
        power *= den
        for m,(a,b) in enumerate(systems):
            if n<=m:
                a.append(0)
                b.append(power)
                continue
            if n==m+1:
                a.append(power)
                b.append(0)
            else:
                t = n-k-1
                a.append(num*a[-1]-(stride*a[t] if t>=0 else 0))
                b.append(num*b[-1]-(stride*b[t] if t>=0 else 0))
            # z=L_{m+1} is chosen so that L_n = cap. Check cheap bounds first.
            z,w = u*power-v*b[-1],v*a[-1]
            if not (w<z and den*z<=num*w) or n<k:
                continue
            # Upper clipping requires L_{n-k} >= (lam-1)*cap.
            if (a[n-k]*z+b[n-k]*w)*stride < (num-den)*power*u*a[-1]:
                continue
            levels = [0]*(n+1)
            scale = 1
            for j in range(n,-1,-1):
                levels[j] = scale*(a[j]*z+b[j]*w)
                scale *= den
            if _clipped(levels,power*w,power*u*a[-1],num,den,k):
                return levels,power*w
    raise AssertionError("unreachable")


class Control:
    """Relaxed comparison and policy. 'cap' and 'x' are exp(reserve) stocks."""

    def __init__(self,ratio,loss,cap,*,max_index=50_000):
        self.k = integer(loss,"loss",2)
        self.ratio,self.cap = Q(ratio),Q(cap)
        if self.ratio<=1 or self.cap<1:
            raise ValueError("ratio > 1 and cap >= 1 required")
        self.lam = self.ratio+self.ratio**(-self.k)
        if self.lam>=2:
            raise ValueError("requires positive load")
        self.p,self.c = self.ratio/self.lam,self.lam/2
        self._l,self._d = _lengths(self.lam,self.k,self.cap,integer(max_index,"max_index"))
        self.n = len(self._l)-1
        self.m = self._l.count(self._d)-1
        num,den = self.lam.as_integer_ratio()
        # _c[j+1] = scaled C_j; C_{-1} is the first positive endpoint.
        last = max(self.n,self.k)
        self._c = [den*(self._level(j+1)+self._level(j-self.k))
                   for j in range(-1,last+1)]
        self._cd = num*self._d
        a,b = self.ratio.as_integer_ratio()
        # Integrate G' out to 1. Multiply by b*a**last so the j=-1 term is integral.
        power = a**last
        weight = power*a
        g = prev = 0
        for upper in self._c:
            val = min(upper,self._cd)
            g += (val-prev)*weight
            if val==self._cd:
                break
            prev = val
            weight = (weight//a)*b
        gden = self._cd*power*b
        if not 0<g<gden:
            raise ArithmeticError("continuation at 1 cannot normalize the solution")
        self.base = Q(gden,gden-g)
        # F integral in common units. Keep prefixes for exact off-grid queries.
        weight = power
        area = prev = 0
        self._area = []
        self._ad = power*self._d
        for upper in self._l:
            area += (upper-prev)*weight
            self._area.append(area)
            prev = upper
            weight = (weight//a)*b
        self.mean = self.base*Q(area,self._ad)

    def _level(self,j):
        return self._l[min(j,self.n)] if j>=0 else 0

    def level(self,j):
        return Q(self._level(j),self._d)

    def threshold(self,j):
        if j< -1:
            return Q(0)
        return (self.level(j+1)+self.level(j-self.k))/self.lam

    def value(self,x):
        """V on [0,A]. Below 1 this is the value of a lottery, not a live state."""
        x = Q(x)
        if not 0<=x<=self.cap:
            raise ValueError("stock outside the interpolation interval")
        if x==self.cap:
            return self.mean
        j = bisect_left(self._l,x*self._d)
        y = Q(self._area[j],self._ad)-(self.level(j)-x)/self.ratio**j
        return self.base*y

    def allocation(self,x):
        """Conditional pre-lottery stocks. Resolve ties in favor of the + branch."""
        x = Q(x)
        if not 1<=x<=self.cap:
            raise ValueError("decision requires an active stock")
        j = bisect_left(self._c,x*self._cd)-1
        cost = x*self.lam
        hi = min(self.level(j+1),cost-self.level(j-self.k-1))
        return hi,cost-hi

    def mean_first(self,x):
        """Mean-work maximizing fixed response for one step, then optimal control."""
        x = Q(x)
        if not 1<=x<=self.cap:
            raise ValueError("decision requires an active stock")
        y,z = min(self.cap,x*self.ratio),x/self.ratio**self.k
        return 1+self.p*self.value(y)+(1-self.p)*(self.value(z) if z>=1 else 0)

    def debit_bound(self,epsilon):
        """Guarantee at full usable capacity, epsilon=exp(-B)."""
        eps = Q(epsilon)
        if not 0<eps<=min(Q(1,2),1/(self.c*self.lam**(self.k+1))):
            raise ValueError("debit floor outside the proved range")
        factor = 1-eps/(2*(1-self.p)*(1-eps))
        return max(Q(1),self.mean*factor)

    def work_law(self,x,epsilon=0):
        """For each input return (probability,T) pairs, with T=exp(work).

        With epsilon=0, failed outcomes cost infinite work in this relaxation.
        The positive-floor construction requires the debit bound's conditions.
        """
        x = Q(x)
        y = self.allocation(x)
        e = Q(epsilon)
        if e:
            self.debit_bound(e)
        good = [min(Q(1),v) for v in y]
        d0 = 1-sum(good)/2
        gamma = e*d0/(1-e+e*d0)
        laws = []
        for v,g in zip(y,good):
            t = max(v,Q(1))/(self.c*x)
            p = g*(1-gamma)
            laws.append(tuple((prob,factor) for prob,factor in ((p,t),(1-p,e)) if prob))
        return tuple(laws)
