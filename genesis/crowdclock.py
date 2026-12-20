"""Scale-banded Laplace inversion for the crowding comparison.

For a band of thresholds x in [h/4,h], use the transform of D/h on
a common line. The smoothing noise then has half-width h*Window.width.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import ceil,exp,expm1,log,pi,isfinite

import numpy as np

from .crowding import Forecast,services
from .passage import Window,moments
from .finite import integer


DEFAULT = Window(n=32768,width=.004)


def start(spec: Forecast, h, s):
    if (not isfinite(h) or h<=0 or s.ndim!=1 or not len(s) or
            not np.isfinite(s).all() or np.any(s.real!=1.) or abs(s[-1])<np.abs(s).max()*(1-5.e-15)):
        raise ValueError("expect a vertical line ordered by maximum frequency")
    p = spec.p
    rho,_,v = spec.law.perron()
    last = max(spec.T,ceil((54.-log(h))/log(rho)))
    initial = exp(-last*log(rho)-log(h))
    if last>300000 or not 0.<initial or initial*v.max()*abs(s[-1])**2>2.:
        raise ValueError("inadmissible transform scale")
    second,mean,_ = moments(p,spec.law.keep)
    taylor = .5*np.max(second/v)*mean*initial/h
    return last,initial*v*spec.law.pair,taylor


def vertical(spec: Forecast, h, s):
    """Transform at s/h. Real-arithmetic truncation estimates are per point."""
    last,v,taylor = start(spec,h,s)
    p = spec.p
    u0,u1 = v[0]*s,v[1]*s
    (r0,r1),(t0,t1) = spec.coefficients()
    l = p.local
    total = np.zeros_like(s)
    immigration = spec.opportunities.sum(axis=1)/spec.law.pair
    clear = spec.q
    for j in range(last,0,-1):
        if j<=spec.T:
            total += immigration[j,0]*u0+immigration[j,1]*u1
        if j>1:
            first = clear[j-1]*u0 if j<=spec.T else u0
            mix = (1.-l)*first+l*u1
            extra = first*(1.-mix)
            u0,u1 = r0*mix+t0*extra,r1*mix+t1*extra
    phi = np.exp(-total)
    if not np.isfinite(phi).all() or np.max(np.abs(phi))>1.+1.e-9:
        raise ArithmeticError("invalid vertical transform")
    return phi,taylor,spec.budget()/h


@dataclass
class Band:
    h: float
    window: Window = DEFAULT

    def __post_init__(self):
        if not 1.e-9<=self.h<=1.e8:
            raise ValueError("invalid band")
        w,n,r,L = self.window.width,self.window.n,self.window.order,self.window.period
        s = 1.-2j*pi*np.arange(n+1)/L
        y = s*(w/r)
        scale = (np.sinh(y)/y)**r/(L*s)
        scale[1:] *= 2.
        self.s = s
        self.v0 = scale*np.exp(-w*s)
        self.v1 = scale*np.exp(w*s)
        majorant = (exp(1+w)+exp(-w))*np.abs(scale)
        self.first = majorant@np.abs(s)
        self.second = majorant@np.abs(s)**2

    def evaluate(self,thresholds,transforms):
        """[method, argument]. Error controls exclude floating roundoff."""
        y = np.asarray(thresholds)/self.h
        if y.ndim!=1 or not np.isfinite(y).all() or np.any(y<.25-1.e-12) or np.any(y>1.+1.e-12):
            raise ValueError("requested threshold outside band")
        p = np.array([f[0] for f in transforms])
        initial = self.second*np.array([f[1] for f in transforms])
        schedule = self.first*np.array([f[2] for f in transforms])
        left = p*self.v0
        right = p*self.v1
        mult = np.concatenate([left,right]).T
        sums = np.zeros((len(y),2*len(p)))
        for i in range(0,len(y),24):
            sums[i:i+24] = (np.exp(y[i:i+24,None]*self.s)@mult).real
        sums = sums.T.reshape(2,len(p),len(y))-left.real.sum(axis=1)[:,None]
        return (*self.window.bounds(sums,(initial+schedule)[:,None]),initial,schedule)


def clocks(p,Hs,*,depth=1040,window=DEFAULT,lowest=-14,highest=8,
           methods=("matched","assembly","family","collision"),joint=None,
           retain=1.,time_roots=None):
    """Monotone probability envelopes for hitting H, reusing transforms."""
    Hs = list(Hs)
    specs = services(p,depth,retain=retain)
    rho = specs['matched'].law.perron()[0]
    if (not Hs or lowest>=highest or (highest-lowest)%2 or not methods or
            len(set(methods))!=len(methods) or len(Hs)!=len(set(Hs))):
        raise ValueError("invalid scales, bands or mechanisms")
    args = {}
    for H in Hs:
        integer(H,"threshold",4)
        for name,root in ((None,rho),) if time_roots is None else time_roots.items():
            if not isfinite(root) or root<=1.:
                raise ValueError("clock root must exceed one")
            hi = int(ceil(log(H*2.**(-lowest))/log(root)))
            if hi>100000:
                raise ValueError("too many rounds for inversion")
            args[H if time_roots is None else (H,name)] = H*np.exp(-np.arange(hi+1)*log(root))
    if not args:
        raise ValueError("no clock requested")
    n = sum(map(len,args.values()))
    x = np.concatenate(list(args.values()))
    lower,upper = np.zeros((len(methods),n)),np.ones((len(methods),n))
    init,tail = np.zeros_like(lower),np.zeros_like(lower)
    covered = np.zeros(n,dtype=bool)
    for power in range(lowest+2,highest+1,2):
        h = 2.**power
        take = (x>h/4.)&(x<=h)
        if not take.any():
            continue
        band = Band(h,window)
        if joint is None:
            tf = [vertical(specs[key],h,band.s) for key in methods]
        else:
            values = joint(specs,h,band.s)
            tf = [values[key] for key in methods]
        a,b,c,d = band.evaluate(x[take],tf)
        lower[:,take],upper[:,take] = a,b
        init[:,take],tail[:,take] = c[:,None],d[:,None]
        covered[take] = True
    result = {}
    for i,key in enumerate(methods):
        rates = specs[key].rates().sum(axis=1)
        reach = -expm1(-rates[1])
        offset = 0
        for H,z in args.items():
            cells = slice(offset,offset+len(z))
            offset += len(z)
            lo = np.maximum.accumulate(np.maximum(lower[i,cells],0.))
            hi = np.minimum.accumulate(np.minimum(upper[i,cells],reach)[::-1])[::-1]
            if not np.isfinite(lo+hi).all() or np.any(lo>hi):
                raise ArithmeticError("inconsistent arrival bounds")
            result[key,H] = dict(lower=lo,upper=hi,covered=covered[cells],
                                 initial=init[i,cells],schedule=tail[i,cells])
    return result
