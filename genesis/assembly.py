"""G1–2. Circuits acquired during renewal and first public reads.

Rates are defined in docs/theory/assembly.md. No fitted physical units.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import exp, expm1, isfinite, sqrt

import numpy as np

from .conventions import Convention
from .finite import integer
from .records import probability


@dataclass(frozen=True,slots=True)
class Scheme:
    d: int = 2
    same: float = .95
    setting: float = .65
    reset: float = .8
    success: float = .95
    penalty: float = .04
    local: float = .88
    writer: float = .12
    reader: float = .12
    simultaneous: float = 1.
    linked: float = 0.
    loss: float = 0.
    keep: float = 1.
    reader_law: tuple[float,...] | None = None

    def __post_init__(self):
        self.operation(False)
        if not (self.base<self.same<1 and 0<self.success<1 and 0<self.reset):
            raise ValueError("require informative but uncertain streams, partial success and reset")
        for key in ("penalty","keep"):
            probability(getattr(self,key))
        if self.penalty>=1:
            raise ValueError("writer success must be positive")
        for key in ("writer","reader","simultaneous","linked","loss"):
            v = getattr(self,key)
            if isinstance(v,bool) or not isfinite(v) or v<0.:
                raise ValueError(f"invalid {key} coefficient")
        if self.reader_law is not None:
            w = np.asarray(self.reader_law,dtype=float)
            if (w.shape!=(self.d,) or not np.isfinite(w).all() or
                    np.any(w<0.) or abs(w.sum()-1.)>2.e-13):
                raise ValueError("invalid reading offsets")
            object.__setattr__(self,"reader_law",tuple(float(i) for i in w/w.sum()))

    @property
    def base(self):
        return 1./self.d

    @property
    def theta(self):
        return np.full(self.d,self.base) if self.reader_law is None else np.array(self.reader_law)

    @property
    def g(self):
        return self.success*(1.-self.penalty)

    @property
    def high(self):
        """Blank, matching and nonmatching input probabilities."""
        return np.array([self.base,self.same,(1.-self.same)/(self.d-1)])

    @property
    def gain(self):
        """Expected difference per public read vs a fresh blank, in the G2 limit."""
        return self.reset*(self.same-self.base)*(self.d*(self.theta@self.theta)-1)/(self.d-1)

    def operation(self, writes):
        return Convention(d=self.d,same=self.same,setting=self.setting,reset=self.reset,
                          success=self.g if writes else self.success,local=self.local,change=0.)

    def trials(self, K):
        """Probabilities of gaining circuits and losing a retained one per copy."""
        integer(K,"capacity")
        a,b,h = self.writer/sqrt(K),self.reader/sqrt(K),self.loss/sqrt(K)
        together = (self.simultaneous*self.writer*self.reader+self.linked)/K
        only_w,only_r = a*(1-b),b*(1-a)
        if max(a,b,h)>1 or only_w+only_r+together>1:
            raise ValueError("invalid assembly probabilities at this capacity")
        return np.array([only_w,only_r,together,a,b,h])

    def tickets(self, writes):
        """Rows blank, matched, mismatched. Columns 0, 1, 2 viable, with a reader."""
        p = self.operation(writes).delivered()
        return p[0,[self.d,0,1]]

    def growth(self):
        g = self.g
        gains = g*(1+self.reset*(self.high[:2]-self.setting))
        two = g*g*self.reset*self.high[:2]*(1-self.setting)
        home = self.local*(gains-two)
        return np.column_stack([gains-home,home])

    def threshold(self):
        """Local priority for unit low-density growth. May exceed one."""
        p = self.tickets(True)
        r0,r1 = 1-p[:2,0]
        t0,t1 = p[:2,2]
        return (1-r0-t0)/(r1*(1-t0)-r0*(1-t1))

    def survival(self):
        """Nonextinction from blank vs first useful exposure in the branching law."""
        p = self.tickets(True)
        r0,r1 = 1-p[:2,0]
        t0,t1 = p[:2,2]
        h = self.local
        z = max(0.,r0*(1-h+h*t1)-(1-h*r1)*(1-t0))/((1-h*r1)*t0+r0*h*t1)
        a = r0*z/(1-t0+t0*z)
        return np.array([a,r1*z+t1*a*(1-z)])

    @property
    def reader_blank(self):
        return self.success*(1+self.reset*(self.base-self.setting))

    def means(self):
        """All complete origins. Rows simultaneous, reader-first, writer-first.

        Two columns for a blank or a valid reserved mark at initial deployment.
        This is before thinning by matching offsets or establishment.
        """
        g,a,b = self.g,self.reader_blank,self.writer*self.reader
        c = self.success/(1-self.success)
        s = self.local*self.keep
        w = b*g/(1-g)
        return c*np.array([[self.simultaneous*b+self.linked,0.],[b*a/(1-a),0.],
                           [w*(1-s),w*s]])

    def arrival_means(self, rounds):
        """Mean complete origin counts before match or survival selection, at 1..rounds."""
        out = np.empty((integer(rounds,"rounds"),3,2))
        bare,w,r = 1.,0.,0.
        x = self.simultaneous*self.writer*self.reader+self.linked
        h = self.local*self.keep
        for t in range(rounds):
            bare *= self.success
            y = self.reader*self.g*w
            out[t] = [[x*bare,0.],[self.writer*self.reader_blank*r,0.],
                      [(1-h)*y,h*y]]
            w = self.g*w+self.writer*bare
            r = self.reader_blank*r+self.reader*bare
        return out

    def summary(self):
        p = self.survival()
        rate = self.means()@p/self.d
        z = rate.sum()
        root = np.linalg.eigvals(self.growth()).real.max()
        chance = -expm1(-z)
        if z>0:
            one = z*exp(-z)/chance
            one_sign = sum(exp(-z*(1-x))*(-expm1(-z*x)) for x in self.theta)/chance
        else:
            one = one_sign = None
        return dict(rho=root,threshold=self.threshold(),blank=p[0],valid=p[1],
                    simultaneous=rate[0],reader_first=rate[1],writer_first=rate[2],
                    rate=z,establish=chance,one_origin=one,one_offset=one_sign,
                    gain=self.gain)

    def perron(self):
        """Root, asymptotic fractions and dual weights in a growing matched family."""
        m = self.growth()
        rho = np.linalg.eigvals(m).real.max()
        if rho<=1 or self.survival()[0]<=0:
            raise ValueError("no strictly growing family")
        pi = np.array([m[1,0],rho-m[0,0]])
        pi /= pi.sum()
        h = np.array([m[0,1],rho-m[0,0]])
        h /= pi@h
        return rho,pi,h

    def contact_constant(self):
        rho,pi,_ = self.perron()
        home = self.local*(pi@(1-self.tickets(True)[:2,0]))
        return (rho-home)*(1-home)/(rho*rho-1)

    def contact_summary(self, parts):
        """Law through a census with given complete-origin masses in units of sqrt(K).

        This conditions on the limiting amplitudes, without observing the offsets.
        Counts include reads in the current census. The variance formula is for
        iid uniform offsets only.
        """
        parts = np.asarray(parts,dtype=float)
        if parts.ndim!=1 or not np.all(np.isfinite(parts)) or np.any(parts<0):
            raise ValueError("expected nonnegative finite masses")
        scale = self.contact_constant()
        mean = 0.
        pairs = 0.
        mass = sq = 0.
        for x in parts:
            mean += 2*scale*x*mass
            pairs += (2*scale*x)**2*sq
            mass += x
            sq += x*x
        var = None
        if np.all(self.theta==self.base):
            var = (2*self.reset*self.base*(1-self.base)*mean+
                   (self.reset*(self.same-self.base))**2*pairs/(self.d-1))
        return dict(mean=mean,any=-expm1(-mean),compatible=mean*(self.theta@self.theta),
                    net=mean*self.gain,variance=var)
