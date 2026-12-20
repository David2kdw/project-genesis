"""H2. Label-dependent access to one-use marks with blind placement.

All predictions refer to the balanced interior regime in docs/theory/audience.md.
The rule holds the external signal and the availability at balance fixed.
"""
from __future__ import annotations

from dataclasses import dataclass,replace
from math import exp,expm1,isfinite,lgamma,log,sqrt

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ndtr

from .conventions import Convention
from .finite import integer
from .records import probability
from .traffic import Blind,rates


def allocation_noise(service: Blind,z):
    """Variance per site, then O(1) mean-count correction at a given ticket load."""
    f = -expm1(-z)
    a = exp(-z)
    h = service.retry
    u = exp(-h*(z-f))
    g = u*(1.-h*a)
    second = h*u*(2.-h*a)
    spread = a*(f-z*a)
    var = g*g*spread+a*u*(1-u)-a*a*h*h*(z-f)*u*u
    bias = .5*(g*z*a+second*spread+a*u*h*h*(z-f))
    return var,bias


@dataclass(frozen=True,slots=True)
class Audience:
    rule: Convention
    k: int
    visibility: float
    delta: float = 0.
    service: Blind = Blind()

    def __post_init__(self):
        integer(self.k,"labels",2,32)
        if not 0.<probability(self.visibility)<1.:
            raise ValueError("mean visibility must be interior")
        if not isfinite(self.delta) or self.home< -1.e-14 or self.home>1.+1.e-14 or (
                self.other< -1.e-14 or self.other>1.+1.e-14):
            raise ValueError("infeasible label preference")
        if not isinstance(self.service,Blind):
            raise ValueError("invalid allocation")
        rates(self.rule)

    @property
    def home(self):
        return self.visibility+(1.-1./self.k)*self.delta

    @property
    def other(self):
        return self.visibility-self.delta/self.k

    @property
    def access(self):
        return np.clip(self.other+np.eye(self.k)*self.delta,0.,1.)

    @property
    def a(self):
        return rates(self.rule)[0]

    @property
    def b(self):
        return rates(self.rule)[1]

    def as_neutral(self):
        return replace(self,delta=0.)

    @property
    def lower_upper(self):
        x = self.service.roots(self.a,self.b*self.visibility)
        if len(x)!=2:
            raise ValueError("requires strict interior high branch")
        return x

    def deterministic(self,current,previous):
        """Site fractions per label. The previous vector gives sector mark densities."""
        x,w = (np.asarray(v,dtype=float) for v in (current,previous))
        for v in (x,w):
            if (v.shape!=(self.k,) or not np.isfinite(v).all() or
                    v.min()<0. or v.sum()>1.+1.e-12):
                raise ValueError("invalid site fractions")
        z = x*(self.a+self.b*(self.access@w))
        return z*self.service.acceptance(z.sum())

    def initial(self,K):
        integer(K,"capacity",self.k,1<<27)
        per = round(K*self.lower_upper[1]/self.k)
        if per<1 or per*self.k>=K:
            raise ValueError("cannot represent balanced high density")
        return np.full(self.k,per,dtype=np.int64)

    def second(self,exposure):
        """Single-site raw second moment after randomizing its exposure."""
        p = self.rule
        m = p.base+(p.same-p.base)*exposure
        return self.a+self.b*exposure+2*p.success**2*p.reset*m*(1.-p.setting)

    def noise(self,n,m):
        """Joint observation variance/bias at neutral visibility and given densities."""
        n,m = probability(n),probability(m)
        e = self.visibility*m
        A = self.a+self.b*e
        P = n*A
        V = n*(self.second(e)-A*A)-self.b**2*n**2*self.visibility**2*m*(1.-m)
        W,Sbias = allocation_noise(self.service,P)
        slope,curve = self.service.derivatives(P)
        U = V*slope**2+W
        return V,W,U,Sbias+.5*curve*V

    def centre(self,n,m,K):
        """Neutral ticket mean, first order and bias-adjusted population count means."""
        P = n*(self.a+self.b*self.visibility*m)
        target = K*self.service.cover(P)
        return K*P,target,target+self.noise(n,m)[3]

    def constants(self):
        low,N = self.lower_upper
        A = self.a+self.b*self.visibility*N
        P = N*A
        c = 1./A
        s = self.service.derivatives(P)[0]
        C = self.b*self.delta*N/(self.k*A)
        V,W,U,bias = self.noise(N,N)
        x = N/self.k
        Vc = x*(self.second(self.visibility*N)-A**2)-self.b**2*x**3*self.delta**2
        D = c*c*Vc+x*(1.-c)
        out = dict(low=low,N=N,A=A,load=P,s=s,c=c,C=C,V=V,W=W,U=U,D=D,Vc=Vc,
                   bias=bias,J_ticket=1./sqrt(V),J_people=s/sqrt(U))
        if min(V,W,U,D,Vc)<=0.:
            raise ArithmeticError("invalid balanced covariance")
        if C>0.:
            r = .5*(1+sqrt(1.+4*C))
            l = 1.-r
            F = D*r*r/((r-l)**2*(r*r-1.))
            out.update(r=r,l=l,F=F)
        if C<0.:
            lag = D/(-C*(1.+C)*(2.-C))
            out.update(lag=lag,alpha=self.b*self.delta*(self.k-1)*lag)
        return out

    def strength(self,T,K,obs="ticket"):
        integer(T,"duration",1)
        integer(K,"capacity",self.k)
        const = self.constants()
        if obs not in ("people","ticket"):
            raise ValueError("unknown observable")
        J = const["J_"+obs]
        if self.delta<0.:
            return const["alpha"]*J*sqrt(T/K)
        if self.delta>0.:
            r = const["r"]
            return (self.b*self.delta*J*const["F"]/r
                    *sqrt(expm1(4*T*log(r))/(K*expm1(4*log(r)))))
        return 0.

    def predict(self,T,K,obs="ticket"):
        v = self.strength(T,K,obs)
        if self.delta>0:
            return growing(v,self.k-1)
        return stable(v)


def stable(shift):
    if not isfinite(shift) or shift>0.:
        raise ValueError("expected a nonpositive shift")
    cut = .5*shift
    return dict(strength=shift,cut=cut,alt_mean=shift,alt_variance=1.,
                sensitivity=ndtr(-cut),specificity=ndtr(-cut),accuracy=ndtr(-cut))


def mix_integral(x,shift,df,density=False):
    """Normal plus scaled chi square CDF, or scaled difference of densities."""
    mult = exp((1-df/2)*log(2.)-lgamma(df/2))
    top = sqrt(df)+13.
    def f(z):
        w = shift*z*z
        chi = mult*z**(df-1)*exp(-.5*z*z)
        if density:
            v = w*(x-.5*w)
            if abs(x)<=32.:
                return chi*expm1(v)
            return chi*(exp(-.5*(x-w)**2)-exp(-.5*x*x))
        return chi*ndtr(x-w)
    pts = [sqrt((x+y)/shift) for y in (-10,-4,-1,0,1,4,10) if 0.<x+y<shift*top*top]
    return quad(f,0,top,points=pts,epsabs=2.e-13,epsrel=2.e-12)[0]


def growing(shift,df):
    """Positive shift mixture vs N(0,1) with equal priors."""
    integer(df,"contrast directions",1,31)
    if not 0.<shift<=1.e4:
        raise ValueError("shift outside numerical range")
    if shift<1.e-7:
        cut = .5*shift*(df+2)
    else:
        high = 2.
        while mix_integral(high,shift,df,True)<0 and high<31.:
            high = min(31.,high*1.5)
        cut = brentq(lambda t:mix_integral(t,shift,df,True),0.,high)
    sens = 1.-mix_integral(cut,shift,df)
    spec = ndtr(cut)
    return dict(strength=shift,cut=cut,alt_mean=shift*df,alt_variance=1.+2*df*shift**2,
                sensitivity=sens,specificity=spec,accuracy=.5*(sens+spec))


def label_scale(model: Audience,T):
    """Small-noise scale of K times the squared contrast at a fixed time.

    Valid with initially exactly balanced label counts for two dates.
    """
    integer(T,"time",1,500)
    cfg = model.constants()
    C = cfg["C"]
    older,prev = 0.,1.
    scale = 0.
    for _ in range(T):
        scale += prev**2
        older,prev = prev,prev+C*older
    return cfg["D"]*scale


def label_test(model: Audience,T):
    """Forecast the accuracy of a visible-label census at date T."""
    from scipy.special import gammainc
    x,y = (label_scale(m,T) for m in (model.as_neutral(),model))
    df = model.k-1
    if abs(1-y/x)<1.e-12:
        cut = x*df
    else:
        cut = df*log(y/x)/(1/x-1/y)
    a,b = (gammainc(df/2,cut/(2*v)) for v in (x,y))
    sens,spec,direction = (1-b,a,1) if y>x else (b,1-a,-1)
    return dict(null_scale=x,alt_scale=y,direction=direction,cut=cut,sensitivity=sens,
                specificity=spec,accuracy=.5*(sens+spec))
