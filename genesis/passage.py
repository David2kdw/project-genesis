"""Integer-round forecasts for G with bounded smoothing and exponential damping.

See docs/theory/passage.md for the inequalities. Bounds assume ideal arithmetic.
A row is a prediction from the limiting law, never a guarantee at finite K.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import ceil, cosh, exp, expm1, isfinite, log, pi

import numpy as np

from .assembly import Scheme
from .finite import integer
from .recovery import Retention


@dataclass(frozen=True)
class Window:
    """Period in units of the amplitude threshold. The noise support is ±width."""
    width: float = .008
    n: int = 16384
    order: int = 8
    period: float = 18.

    def __post_init__(self):
        integer(self.n,"Fourier cutoff",8,1<<20)
        integer(self.order,"smoothing order",1,32)
        if not (.00001<=self.width<.5 and 3.<=self.period<=60.):
            raise ValueError("invalid smoothing or period")

    @property
    def tail(self):
        r,w,L = self.order,self.width,self.period
        return (exp(1+w)+exp(-w))/(pi*r)*(r*L*cosh(w/r)/(2*pi*self.n*w))**r

    @property
    def alias(self):
        return exp(-self.period)

    def coefficients(self):
        """Use frequency pairs, with frequency zero included once."""
        s = 1.-2j*pi*np.arange(self.n+1)/self.period
        y = s*(self.width/self.order)
        smooth = (np.sinh(y)/y)**self.order
        a = np.exp(-s*self.width)
        b = np.exp(np.array([[1-self.width],[1+self.width]])*s)
        coeff = (b-a)*smooth/(self.period*s)
        coeff[:,1:] *= 2.
        return s,coeff

    def bounds(self,values,initial=0.):
        """Two finite Fourier sums of CDFs of the smoothed law -> P(D>=x)."""
        lo,hi = values
        err = self.tail+initial
        return 1.-hi-err,1.-lo+err+self.alias


def moments(rule: Scheme,retain=1.):
    """Matched origin H second moments, then total D first and second moments."""
    law = Retention(rule,retain)
    rho,_,h = law.perron()
    t = rule.tickets(True)[:2,2]
    # A two-child event yields one blank and one child with the mixed mark.
    b = 2*t*law.pair**2*h[0]*((1-rule.local)*h[0]+rule.local*h[1])
    second = np.linalg.solve(rho**2*np.eye(2)-law.pair*rule.growth(),b)

    def value(r,hv):
        m = rule.writer*rule.reader
        x = rule.local*rule.keep
        sa = rule.success/(r-rule.success)
        w_rate,r_rate = law.single_rates
        sr = r_rate/(r-r_rate)
        sw = w_rate/(r-w_rate)
        return sa/rule.d * ((m*(rule.simultaneous+sr)+rule.linked)*hv[0]+
                            m*sw*((1-x)*hv[0]+x*hv[1]))
    mean = value(rho,h)
    return second,mean,value(rho**2,second)+mean**2


def dynamics(p):
    return (p.d,p.same,p.setting,p.reset,p.success,p.penalty,p.local)


@dataclass
class Curve:
    rho: float
    m: float
    probability: float   # 1 - the atom at zero
    log_origin: float
    window: Window
    initial: np.ndarray
    sums: np.ndarray
    lower: np.ndarray
    upper: np.ndarray

    def midpoint(self):
        return .5*(self.lower+self.upper)


def calendar(rules: dict[str,Scheme], m: float, last: int, *,
             window=Window(), start=52., retain=1.) -> dict[str,Curve]:
    """Bounds for P(D >= m / rho^j) at all integers j from zero to last.

    Reuse every branching recursion for mixtures with the same growth rules.
    The start parameter controls truncation of the geometric recursion.
    """
    if not rules or not isfinite(m) or m<=0 or not 16.<=start<=120.:
        raise ValueError("invalid threshold, start or rules")
    last = integer(last,"last round",0)
    first = next(iter(rules.values()))
    if not all(dynamics(rule)==dynamics(first) for rule in rules.values()):
        raise ValueError("separate growth laws require separate recursions")
    stock = Retention(first,retain)
    rho,_,h = stock.perron()
    step = log(rho)
    extra = max(0,int(ceil((start-log(m))/step)))
    z0 = -log(m)-extra*step
    if z0 < -500 or last+extra>2*10**5 or last*step-log(m)>60.:
        raise ValueError("growth, duration or threshold outside numerical range")
    s,coeff = window.coefficients()
    factor = exp(z0)
    if factor*h.max()*abs(s[-1])**2>2.:
        raise ValueError("need an earlier transform start")
    u0,u1 = factor*h[0]*s,factor*h[1]*s
    # Closed initialization over all past arguments for the linearized law.
    a,g,y = first.success,*stock.single_rates
    sh0,sh1 = (a/(rho-a))*u0,(a/(rho-a))*u1
    read = (y/(rho-y))*sh0
    wr0,wr1 = (g/(rho-g))*sh0,(g/(rho-g))*sh1
    law = first.tickets(True)
    r0,r1 = 1.-law[:2,0]
    t0,t1 = stock.pair*law[:2,2]
    local = first.local
    work = {}
    values = {}
    for name,rule in rules.items():
        b = rule.writer*rule.reader
        d = rule.d
        mix = local*rule.keep
        work[name] = ((b*rule.simultaneous+rule.linked)/d,b/d,b*(1-mix)/d,b*mix/d)
        values[name] = np.empty((2,last+1))
    for j in range(-extra,last+1):
        if j>=0:
            for key,(b0,b1,b2,b3) in work.items():
                total = b0*sh0+b1*read+b2*wr0+b3*wr1
                phi = np.exp(-total)
                values[key][:,j] = (coeff@phi).real
        if j<last:
            read = y*(read+sh0)
            wr0,wr1 = g*(wr0+sh0),g*(wr1+sh1)
            sh0,sh1 = a*(sh0+u0),a*(sh1+u1)
            x = stock.pair*(u0+local*(u1-u0))
            both = u0*(1-x)
            u0,u1 = r0*x+t0*both,r1*x+t1*both

    curves = {}
    base = np.max(np.abs(coeff)@(np.abs(s)**2))*factor*np.exp(step*np.arange(last+1)-log(m))
    for name,sums in values.items():
        rule = rules[name]
        probability = -expm1(-Retention(rule,retain).rate())
        second,mean,_ = moments(rule,retain)
        initial = .5*np.max(second/h)*mean*base
        lower,upper = window.bounds(sums,initial)
        lower = np.maximum.accumulate(np.maximum(lower,0.))
        upper = np.minimum.accumulate(np.minimum(upper,probability)[::-1])[::-1]
        if not (np.isfinite(sums).all() and np.isfinite(initial).all() and
                (lower<=upper+1.e-11).all()):
            raise ArithmeticError("inconsistent damping or arithmetic")
        # Tiny crossings are a floating-point diagnostic, never order silently.
        if (lower>upper).any():
            raise ArithmeticError("tiny interval crossing, review accuracy")
        curves[name] = Curve(rho,m,probability,z0,window,initial,sums,lower,upper)
    return curves
