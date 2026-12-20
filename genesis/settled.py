"""Optimal expected duration at fixed *total* energy, with all costs settled.

Every branch of every operation can pay the full load. The variable x is
exp(remaining total energy in k_B T). See docs/theory/settled.md.
"""
from __future__ import annotations

from bisect import bisect_left
from fractions import Fraction as Q
from itertools import count

from .finite import integer


def _segments(lam,k,cap,max_index):
    num,den=lam.as_integer_ratio()
    u,v=cap.as_integer_ratio()
    stride=den**(k+1)
    g=2*den-num
    # a[j] is den**j times the coefficient of t=K0-1.
    # s[j] is den**(j-1) times the sum of the previous coefficients.
    a,s=[1],[0]
    power=1
    for n in count():
        if n>max_index:
            raise ArithmeticError("marginal index limit exceeded, increase max_index")
        a.append(num*a[n]-(stride*a[n-k] if n>=k else 0))
        s.append(den*s[n]+a[n])
        # Candidate t, found by setting K_n=cap.
        z=(u-v)*power+v*g*s[n]
        w=v*a[n]
        delta=a[n+1]-den*a[n]
        if z*delta<=w*g*a[n]:
            # First cap n. The hypothetical K_{n+1} does not increase.
            # Scale all endpoint offsets from 1 by a common denominator.
            div=power*w
            levels=[0]*(n+1)
            mult=1
            for j in range(n,-1,-1):
                levels[j]=mult*(a[j]*z-g*s[j]*w)
                mult*=den
            for j,l in enumerate(levels):
                prev=levels[j-1] if j else 0
                low=levels[j-k] if j>=k else 0
                high=levels[min(n,j+1)]
                if not prev<l or num*l!=min(num*levels[-1],g*div+den*(low+high)):
                    raise ArithmeticError("endpoint certificate failed")
            if (v*levels[-1]!=(u-v)*div or num*levels[0]<g*div):
                raise ArithmeticError("invalid extreme anchor")
            def upper(i):
                num0=a[i+1]-den*a[i]
                return 1+Q(g*(a[i]*a[i]-s[i]*num0),den**i*num0)
            low_anchor=upper(n-1) if n else 2/lam
            return levels,div,(low_anchor,upper(n))
        power*=den
    raise AssertionError("unreachable")


class Settled:
    """Full-cost optimal comparison. A shortfall before starting counts zero."""

    def __init__(self,ratio,loss,cap,*,max_index=50_000):
        self.k=integer(loss,"loss",2)
        self.ratio,self.cap=Q(ratio),Q(cap)
        if self.ratio<=1 or self.cap<1:
            raise ValueError("ratio > 1 and cap >= 1 required")
        self.lam=self.ratio+self.ratio**(-self.k)
        if self.lam>=2:
            raise ValueError("requires positive load")
        self.p,self.c=self.ratio/self.lam,self.lam/2
        self.start=1/self.c
        self._l,self._d=[],1
        self.mean=self.slope=Q(0)
        self.n=-1
        self.anchors=None
        self.contact=None
        if self.cap<self.start:
            return
        self._l,self._d,self.anchors=_segments(
            self.lam,self.k,self.cap,integer(max_index,"max_index"))
        self.n=len(self._l)-1
        self.contact=min(self.cap,(self.level(0)+1)/self.lam)
        self.slope=1/(self.start-1-(self.ratio-1)*(self.contact-self.start))
        if self.slope<=0 or not self.start<=self.contact<=self.level(0):
            raise ArithmeticError("invalid scale or envelope contact")
        a,b=self.ratio.as_integer_ratio()
        weight=a**self.n
        self._ad=weight*self._d
        area=prev=0
        self._area=[]
        for upper in self._l:
            area+=(upper-prev)*weight
            self._area.append(area)
            prev=upper
            weight=(weight//a)*b
        self.mean=self.slope*Q(area,self._ad)

    def level(self,j):
        """Endpoint K_j as exp(total energy). Terminal endpoint is 1."""
        return 1+Q(self._l[min(j,self.n)],self._d) if j>=0 and self.n>=0 else Q(1)

    def threshold(self,j):
        return (self.level(j+1)+self.level(j-self.k))/self.lam

    def value(self,x,*,envelope=False):
        """Actual duration. Set envelope=True for a lottery with mean stock x."""
        x=Q(x)
        if not 1<=x<=self.cap:
            raise ValueError("stock outside total capacity")
        if self.n<0 or (not envelope and x<self.start):
            return Q(0)
        if x==self.cap:
            return self.mean
        if not envelope and x<self.contact:
            return 1+self.slope*self.ratio*(x-self.start)
        j=bisect_left(self._l,(x-1)*self._d)
        return self.slope*(Q(self._area[j],self._ad)-(self.level(j)-x)/self.ratio**j)

    def allocation(self,x):
        """Conditional mean stock after paying the full load."""
        x=Q(x)
        if not self.start<=x<=self.cap:
            raise ValueError("need an active stock")
        if x<=self.contact:
            return self.lam*x-1,Q(1)
        j=bisect_left(self._l,(x-1)*self._d)
        hi=min(self.level(j+1),self.lam*x-self.level(j-self.k-1))
        return hi,self.lam*x-hi

    def lottery(self,y):
        """Resolve a mean into (probability, endpoint index) pairs. -1 is dead."""
        y=Q(y)
        if self.n<0 or not 1<=y<=self.cap:
            raise ValueError("lottery outside a feasible stock interval")
        if y==1:
            return ((Q(1),-1),)
        j=bisect_left(self._l,(y-1)*self._d)
        a,b=self.level(j-1),self.level(j)
        if y==b:
            return ((Q(1),j),)
        z=(y-a)/(b-a)
        return ((z,j),(1-z,j-1))

    def branches(self,x):
        """At an active stock, two lotteries over endpoints, conditional on +/-."""
        return tuple(self.lottery(y) for y in self.allocation(x))

    def work_law(self,x):
        """Two conditional laws over T=exp(work) including terminal returns."""
        x=Q(x)
        return tuple(tuple((prob,self.level(j)/(self.c*x)) for prob,j in row)
                     for row in self.branches(x))

    def mean_first(self,x):
        """Use the fixed q=P once, then the optimal policy. No spill is reused."""
        x=Q(x)
        if not self.ratio**self.k<=x<=self.cap:
            raise ValueError("cannot guarantee payment for the mean action")
        y,z=min(self.cap,x*self.ratio),x/self.ratio**self.k
        return 1+self.p*self.value(y)+(1-self.p)*self.value(z)
