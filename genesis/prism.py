"""Moving below scalar tangency on a triangular prism. See docs/theory/prism.md."""
from __future__ import annotations

from dataclasses import dataclass
from math import log,pi,sqrt

from scipy.special import ndtr,ndtri

from .conventions import Convention
from .regular_clock import Critical,critical
from .saddle import physical
from .traffic import Blind


@dataclass(frozen=True,slots=True)
class Tilt:
    critical: Critical
    J: float
    sigma: float
    nu: float
    A: float
    border: float
    net: float

    @property
    def z(self):
        return self.critical.scalar

    def initial(self,K,target):
        if not 0.<target<1. or K<1:
            raise ValueError("capacity and target")
        return -ndtri(.5*target)*self.sigma/sqrt(K)

    def predicted(self,K,cut):
        return 2.*ndtr(-cut*sqrt(K)/self.sigma)

    def gap(self,capacity,multiple=1.):
        if capacity<=1 or multiple<=0.:
            raise ValueError("invalid capacity or multiplier")
        return multiple*self.border/log(capacity)**2

    def rule_at(self,gap):
        return physical(self.critical.rule,self.z.B-gap,.5)

    def expansion(self,gap):
        z = self.z
        h = sqrt(z.alpha*gap/z.kappa)
        time = pi/(2*z.kappa*h)+self.A*log(1./h)
        return time,self.J*time-self.nu/z.kappa*log(1./h)

    def reference(self,gap,edge=.8,limit=1000000):
        """Balanced orbit, stopping at the first given fraction of theta. Stable log gain."""
        z,S = self.z,self.critical.service
        n,m,u,l = z.theta,z.theta,None,0.
        B = z.B-gap
        if not 0.<B<z.B or not 0.<edge<1.:
            raise ValueError("invalid gap or crossing level")
        for i in range(1,limit+1):
            A = z.a+B*m
            C = B*m/(3.*A)
            u = 1. if u is None else 1.+C/u
            l += log(u)
            n,m = S.cover(n*A),n
            if n<=z.theta*edge:
                return i,l,n
        raise TimeoutError("still above reference threshold")

    def curve(self,gap,s,*,old=0.,stop=100000):
        """Nonnegative signed slice at the stated setting and moving source."""
        z,S = self.z,self.critical.service
        n,m,w = z.theta,z.theta,old
        B = z.B-gap
        if not 0.<=gap<z.B/4. or not 0.<=s<=1. or not 0.<=old<=1.:
            raise ValueError("outside two-root prism range")
        for i in range(stop+1):
            e = B*(1.+s*w/3.)
            yield i,n,m,s,w,e
            gain = B*m/(3.*(z.a+B*m))
            n,m = S.cover(n*(z.a+e*m)),n
            s,w = (s+gain*w)/(1.+gain*s*w),s

    def classify(self,gap,s,*,stop=100000):
        """-1,1 with finite witnesses, or 0 if numerically unresolved."""
        z,S = self.z,self.critical.service
        lower = .35*z.theta
        if S.cover(lower*(z.a+(4*z.B/3)*lower))>=lower:
            raise ValueError("no lower barrier for this setting")
        for i,n,m,u,w,e in self.curve(gap,s,stop=stop):
            if max(n,m)<lower:
                return -1,i
            if e>z.B and min(n,m)>z.theta:
                return 1,i
        return 0,i

    def calibrate(self,K,target,*,precision=37):
        """Bisection in the gap for a given signed bias. No stochastic outcomes."""
        lo,hi = 0.,self.z.B*(.25-1.e-7)
        s = self.initial(K,target)
        if self.classify(hi,s)[0]!=-1:
            raise ArithmeticError("cut not bracketed")
        for _ in range(precision):
            mid = .5*(lo+hi)
            outcome,date = self.classify(mid,s)
            if outcome>0:
                lo = mid
            elif outcome<0:
                hi = mid
            else:
                raise ArithmeticError(f"cannot classify at {date}")
        return .5*(lo+hi)

    def cut(self,gap,*,precision=42):
        lo,hi = 0.,1.
        if self.classify(gap,hi)[0]!=1:
            raise ValueError("no high witness at full bias")
        for _ in range(precision):
            s = .5*(lo+hi)
            v,i = self.classify(gap,s)
            if v>0:
                hi = s
            elif v<0:
                lo = s
            else:
                raise ArithmeticError(f"cannot classify at {i}")
        return .5*(lo+hi)


def scales(setting=.15):
    q = critical(Convention(8,.96,setting,.97,.99,0,0),Blind(1.),"prism")
    z = q.scalar
    J = log(q.r)
    nu = z.B*z.a/(3*(z.a+z.B*z.theta)**2*q.r*(2*q.r-1))
    A = 3*z.start_log
    return Tilt(q,J,sqrt(6*q.H/(q.r*q.r-1.)),nu,A,pi*pi*J*J/(z.kappa*z.alpha),
                A*J-nu/z.kappa)
