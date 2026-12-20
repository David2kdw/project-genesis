"""G3. Continuing loss, regained reading and writing, and strict consensus."""
from __future__ import annotations

from dataclasses import dataclass
from math import exp, expm1, isfinite, log

import numpy as np

from .assembly import Scheme
from .records import probability


@dataclass(frozen=True)
class Retention:
    """Single-circuit fidelity per copy, independent of the exposure mechanism."""
    rule: Scheme
    keep: float

    def __post_init__(self):
        probability(self.keep)

    @property
    def pair(self):
        return self.keep**2

    @property
    def root(self):
        return self.pair * self.rule.perron()[0]

    @property
    def single_rates(self):
        return self.keep*self.rule.g,self.keep*self.rule.reader_blank

    def perron(self):
        rho,pi,h = self.rule.perron()
        if self.pair*rho<=1.:
            raise ValueError("no strictly growing pair with this retention")
        return self.pair*rho,pi,h

    def survival(self):
        p = self.rule
        law = p.tickets(True)
        r0,r1 = 1.-law[:2,0]
        t0,t1 = law[:2,2]
        a,x = self.pair,p.local
        if a==0.:
            return np.zeros(2)
        z = max(0.,a*r0*(1.-x+x*a*t1)-(1-x*a*r1)*(1-a*t0))
        z /= ((1-x*a*r1)*a*t0+r0*x*a*a*t1)
        blank = r0*z/(1-a*t0*(1-z))
        return np.array([blank,r1*z+a*t1*blank*(1.-z)])

    def means(self):
        """Early origins in the branching approximation, before sign or survival."""
        p = self.rule
        m = p.writer*p.reader
        x = p.local*p.keep
        g,y = self.single_rates
        w = g*m/(1.-g)
        return p.success/(1.-p.success)*np.array(
            [[p.simultaneous*m+p.linked,0.],[m*y/(1-y),0.],[(1.-x)*w,x*w]])

    def rate(self):
        return float(np.sum(self.means()@self.survival()/self.rule.d))

    def contact_constant(self):
        root,pi,_ = self.perron()
        p = self.rule
        home = p.local*(pi@(1.-p.tickets(True)[:2,0]))
        # Marked locations are lost to a reservation even if that child
        # subsequently drops one circuit. Only ticket production is thinned.
        return (root-self.pair*home)*(1-home)/(root**2-1)

    def singles(self):
        """Writer-only, blank reader-only, marked reader-only per complete carrier."""
        p = self.rule
        root,pi,_ = self.perron()
        g,y = self.single_rates
        injection = (1.-self.keep)*self.keep*p.perron()[0]
        writer = injection/(root-g)
        high = injection*pi[1]/root
        fav = p.success*(1.+p.reset*(p.same-p.setting))
        blank = (injection*pi[0]+self.keep*fav*high)/(root-y)
        return np.array([writer,blank,high])

    def acquired(self):
        """Amplitude rates of new J pairs through one-circuit intermediates."""
        p = self.rule
        W,B,V = self.singles()
        g,y = self.single_rates
        fav = p.success*(1.+p.reset*(p.same-p.setting))
        return np.array([p.reader*g*W,p.writer*(y*B+self.keep*fav*V)])

    def survive_sum(self, *, tol=1.e-13, length=None):
        """Discounted probability an unbroken family is present at age n.

        Rows indicate agreeing/disagreeing settings. Columns blank and retained
        first exposure. Include ages 0 through length-1 when length is specified.
        """
        root = self.perron()[0]
        if not 0.<tol<1.:
            raise ValueError("invalid tail tolerance")
        if length is None:
            length = max(1,int(np.ceil(-log((root-1)*tol)/log(root))))
        if type(length) is not int or not 1<=length<=500000:
            raise ValueError("invalid number of ages")
        p = self.rule
        law = p.tickets(True)[[[0,1],[0,2]]]
        r,t = 1.-law[:,:,0],law[:,:,2]
        z = np.ones_like(r)
        total = np.zeros_like(r)
        discount = 1./root
        for _ in range(length):
            total += discount*z
            x = self.pair*((1-p.local)*z[:,:1]+p.local*z[:,1:])
            z = r*x+self.pair*t*z[:,:1]*(1.-x)
            discount /= root
        return total

    def recovered(self, *, length=None):
        """Per unit of final size, new living origins and the mismatched subset.

        The rows are indexed by the offset of the population that shed a
        circuit. The entries are total and mismatched respectively.
        """
        p = self.rule
        W,L = self.acquired()
        alive = self.survive_sum(length=length)
        x = p.local*p.keep
        a,b = W*(alive@np.array([1.-x,x]))
        u,v = L*alive[:,0]
        good = a*p.theta+u*p.base
        bad = b*(1.-p.theta)+v*(1.-p.base)
        return np.column_stack([good+bad,bad])

    def agreement(self,z, *, enabled=True):
        """Lower and upper passage bounds given establishment, with rounding."""
        p = self.rule
        root,_,_ = self.perron()
        rate = self.rate()
        theta = p.theta
        if rate<=0 or not (isfinite(z) and z>0):
            raise ValueError("need a positive threshold and an establishment chance")
        new = self.recovered() if enabled else np.zeros((p.d,2))
        one = rate*exp(-rate)*theta/(-expm1(-rate))
        shared = np.exp(-rate*(1.-theta))*(-np.expm1(-rate*theta))/(-expm1(-rate))
        out = {}
        for label,y in (("low",z*root),("high",z)):
            out["origin_"+label] = one@np.exp(-new[:,0]*y)
            out["offset_"+label] = shared@np.exp(-new[:,1]*y)
        # Established labels need not be identical for every origin to be
        # internally matched. Bound that mixture over arbitrary label weights.
        out["matched_low"] = exp(-new[:,1].max()*root*z)
        out["matched_high"] = exp(-new[:,1].min()*z)
        return out
