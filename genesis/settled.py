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

    @property
    def fraction(self):
        """Upper endpoint probability at the only randomized state."""
        if self.n<0:
            raise ValueError("inactive initial stock")
        if not self.n:
            return (self.lam*self.cap-2)/(self.cap-1)
        upper=self.level(self.n-self.k)
        lower=self.level(self.n-self.k-1)
        return ((self.lam-1)*self.cap-lower)/(upper-lower)

    @property
    def bridge(self):
        """Sufficient for a deterministic optimum from every contact stock."""
        return self.n>self.k and self.level(self.k+1)-self.level(self.k)>=self.contact-1

    def deterministic(self,x):
        """Optimal deterministic move to contact or termination, where available.

        Raises ValueError if the local optimal allocation needs another target.
        Feasibility at one x does not imply a deterministic optimal continuation.
        """
        x=Q(x)
        if self.n<0 or not self.contact<=x<=self.cap:
            raise ValueError("this routine requires a contact stock")
        y,z=self.allocation(x)
        if z!=1 and z<self.contact:
            j=bisect_left(self._l,(x-1)*self._d)
            if j==self.k and self.lam*x-self.level(j)>=self.contact:
                y,z=self.lam*x-self.contact,self.contact
            else:
                raise ValueError("cannot reach contact in this marginal segment")
        if y!=1 and y<self.contact:
            raise ValueError("cannot reach contact in this marginal segment")
        return y,z

    @property
    def cutoff(self):
        """A high-stock viability certificate, or None if this test is inconclusive."""
        def width(i):
            return self._l[i]-(self._l[i-1] if i else 0)
        length=0
        for j in range(self.k,self.n):
            length=length+1 if width(j+1)>=width(j-self.k) else 0
            if length==self.k:
                return j-self.k+1
        return None

    def safe_move(self,x):
        """Deterministic optimum on the certified set, including the full stock."""
        x=Q(x)
        cutoff=self.cutoff
        if cutoff is None:
            raise ValueError("no certified high-stock set")
        if not self.start<=x<=self.cap:
            raise ValueError("need an active stock")
        j=bisect_left(self._l,(x-1)*self._d)
        if x==self.level(j) and j<self.n:
            return self.level(j+1),self.level(j-self.k)
        if j<cutoff:
            raise ValueError("stock is outside the certified set")
        if j-self.k>=cutoff:
            return self.allocation(x)
        total=self.lam*x
        lo=self.level(j-self.k-1)
        if total-lo>self.level(j+1):
            lo=self.level(j-self.k)
        return total-lo,lo

    def safe_grid(self,x):
        """Exact, finite grid policy, using lam.denominator equal auxiliary states.

        May have an enormous number of grid points. This returns the laws from
        one grid point without enumerating the full grid.
        """
        x=Q(x)
        if (x*self._d).denominator!=1:
            raise ValueError("start on the exact common-denominator grid")
        outcomes=[]
        for y in self.safe_move(x):
            idx=y*self._d
            j=idx.numerator//idx.denominator
            f=idx-j
            outcomes.append(tuple((p,r) for p,r in ((1-f,Q(j,self._d)),(f,Q(j+1,self._d)))
                                  if p))
        return tuple(outcomes)

    def first_deterministic(self):
        """Best from full with deterministic first quench, free kernels later."""
        if self.n<0:
            return Q(0)
        if self.n>self.k:
            # Both targets include a point of contact.
            return self.mean
        # n=0 or n=k. On all live intervals D is affine between its kinks.
        total=self.lam*self.cap
        points={Q(1),self.start,self.contact,self.cap}
        points.update(self.level(j) for j in range(self.n))
        candidates=points|{total-x for x in points}
        return 1+max(self.p*self.value(y)+(1-self.p)*self.value(total-y)
                     for y in candidates if 1<=y<=self.cap and 1<=total-y<=self.cap)

    def menu_bound(self,size):
        m=integer(size,"number of equal auxiliary states")
        return 1/((1+Q(1,m))*(1+self.p/((1-self.p)*m)))


class TopChain:
    """Exact binary index-chain calculation independent of the stock recursion.

    Interior +1 or -k. At a positive top n, a minus sends the chain to n-k
    with probability f or n-k-1 otherwise. At n=0 only plus followed by the
    lottery's upper branch continues. No states below 0 are active.
    """

    def __init__(self,n,p,loss):
        self.n=integer(n,"top index",0)
        self.k=integer(loss,"loss")
        self.p=Q(p)
        if not 0<self.p<1:
            raise ValueError("need two possible innovations")
        if not self.n:
            return
        a,b=self.p.as_integer_ratio()
        q=b-a
        stride=q*a**self.k if self.n>self.k else 0
        # E_j = (d_j E_0 - c_j) / a^j before applying the top boundary.
        d,c=[1],[0]
        power=1
        for j in range(self.n):
            t=j-self.k
            d.append(b*d[j]-(stride*d[t] if t>=0 else 0))
            c.append(b*(c[j]+power)-(stride*c[t] if t>=0 else 0))
            power*=a
        self.d,self.c,self.power=d[-1],c[-1],power
        self.rows=[]
        for j in (self.n-self.k-1,self.n-self.k):
            z=a**(self.n-j) if j>=0 else 0
            self.rows.append((self.d-(z*d[j] if j>=0 else 0),
                              self.c-(z*c[j] if j>=0 else 0)))
        self.b,self.q=b,q

    def mean(self,f):
        f=Q(f)
        if not 0<=f<=1:
            raise ValueError("invalid conditional lottery")
        if not self.n:
            return 1/(1-self.p*f)
        u,v=f.as_integer_ratio()
        (dl,cl),(du,cu)=self.rows
        d=(v-u)*dl+u*du
        c=(v-u)*cl+u*cu
        # (1-p) times the difference between top and lottery mean is one.
        return Q(self.d*(self.q*c+v*self.b*self.power)-self.c*self.q*d,
                 self.power*self.q*d)
