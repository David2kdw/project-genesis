"""Finite-time Gaussian contrast approximation in H2e.

The coefficients are those in H2. No estimation from archived histories.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import expm1,log,sqrt,pi

import numpy as np
from scipy.special import ndtr,roots_legendre

from .audience import Audience
from .finite import integer


@dataclass(frozen=True,slots=True)
class Approx:
    C: float
    D: float
    weight: float
    discount: float
    df: int
    T: int

    @classmethod
    def start(cls,model: Audience,T,K,obs):
        integer(T,"horizon",1,10**7)
        integer(K,"capacity",model.k,1<<27)
        if obs not in ("ticket","people") or model.delta==0:
            raise ValueError("need an access alternative and an observation type")
        c = model.constants()
        d = c.get("r",1.)**-2
        u = expm1(2*T*log(d))/expm1(2*log(d)) if d!=1. else T
        w = c["J_"+obs]*model.b*model.delta/sqrt(K*u)
        return cls(c["C"],c["D"],w,d,model.k-1,T)

    def moments(self):
        """Differentiate a Gaussian backward recursion at zero."""
        x = self.C
        y = self.D
        w = self.weight
        a = b = h = u = v = j = mu = var = 0.
        for _ in range(self.T):
            mu += .5*y*a
            var += y*u+.5*(y*a)**2
            u,v,j = (u+2*v+j+y*(a+b)**2,
                     x*(u+v+y*a*(a+b)),x*x*(u+y*a*a))
            a,b,h = a+2*b+h,x*(a+b)+w,x*x*a
            w *= self.discount
        return mu*self.df,1.+var*self.df

    def cf(self,theta):
        """Characteristic function, excluding the independent observation noise."""
        y,x = self.D,self.C
        omega = 1j*np.asarray(theta)*self.weight
        a=b=h=z=0.
        for _ in range(self.T):
            den = 1.-y*a
            z = z-.5*np.log(den)
            a,b,h = ((a+2*b+y*b*b)/den+h,x*(a+b)/den+omega,x*x*a/den)
            omega = omega*self.discount
        return np.exp(self.df*z)

    def spectrum(self):
        """Independent dense check of the quadratic form for short histories."""
        from scipy.linalg import solve_triangular
        if self.T>1024:
            raise ValueError("dense check for at most 1024 times")
        n = self.T
        lag = np.eye(n,k=-1)
        mat = np.eye(n)-lag-self.C*np.eye(n,k=-2)
        response = solve_triangular(mat,np.eye(n),lower=True,unit_diagonal=True)
        weights = self.discount**np.arange(n-1,-1,-1)
        # Ends at state T-1. The last independent draw is unused.
        shifted = lag@response
        R = shifted.T@(weights[:,None]*(lag@shifted))
        return .5*self.weight*self.D*np.linalg.eigvalsh(R+R.T)

    def at_cut(self,cut,nodes=160,evaluate=None):
        """CDF of the approximating score by Fourier inversion."""
        integer(nodes,"nodes",8,2000)
        t,weights = roots_legendre(nodes)
        t = 5*(1+t)
        s = self.cf(t) if evaluate is None else evaluate(self,t)
        integrand = np.imag(np.exp(-1j*cut*t-.5*t*t)*s)/t
        return .5-5*(weights@integrand)/pi

    def forecast(self,cut,evaluate=None,nodes=160):
        m,v = self.moments()
        d = 1 if self.weight>0 else -1
        cdf = self.at_cut(cut,nodes,evaluate)
        sensitivity = 1.-cdf if d>0 else cdf
        specificity = ndtr(cut*d)
        return dict(mean=m,variance=v,sensitivity=sensitivity,specificity=specificity,
                    accuracy=.5*(specificity+sensitivity),
                    mean_only=.5*(specificity+ndtr((m-cut)*d)))
