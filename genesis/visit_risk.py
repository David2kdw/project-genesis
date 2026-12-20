"""Sharp raw-risk witnesses for binary visits. See docs/theory/visit-risk.md."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .horizons import Plan,checked,return_count
from .records import probability


@dataclass(frozen=True,slots=True)
class Risk:
    fraction: float
    mean: float
    variance: float

    @property
    def mse(self):
        return float(self.variance+(self.mean-self.fraction)**2)


@dataclass(frozen=True,slots=True)
class Witness:
    risk: Risk
    silence: np.ndarray  # conditional on eligibility


def _profile(n):
    v = np.asarray(n)
    if (v.ndim!=1 or len(v)==0 or v.dtype.kind not in "iu" or np.any(v<1)
            or np.any(v[1:]>v[:-1])):
        raise ValueError("expected nonincreasing positive integer reach counts")
    return v


def first_risk(counts,fraction,silence):
    """Raw first-hit mean and variance. Silence need not obey the design H."""
    n = _profile(counts)
    p = probability(fraction)
    h = checked(silence)
    if len(h)<=len(n):
        raise ValueError("insufficient visits")
    f = p*(h[:len(n)]-h[len(n)])
    variance = np.diff(np.r_[0.,1./n])@(f*(1.-f))
    return Risk(p,float(f[0]),float(variance))


def _peak(a,b,lo=0.,hi=1.):
    """Maximize a*x**2 + b*x when b>=0, on subintervals of [0,1]."""
    x = np.where(a<0.,-.5*b/np.where(a<0.,a,1.),1.)
    x = np.maximum(lo,np.minimum(hi,x))
    return x,(a*x+b)*x


def best_equal(h) -> tuple[int,int,Risk]:
    """Best common depth for the ever-positive fraction under the supplied H."""
    v = checked(h)
    depths = np.arange(1,len(v))
    n = len(depths)//depths
    c = v[1:]
    p,risk = _peak(c*c-(1.-c)**2/n,(1.-c)/n)
    full = .25/n
    j = int(np.argmin(np.maximum(risk,full)))
    pi,late = (p[j],c[j]) if risk[j]>=full[j] else (.5,0.)
    mean = pi*(1.-late)
    return int(n[j]),int(depths[j]),Risk(float(pi),float(mean),float(mean*(1.-mean)/n[j]))


def first_worst(counts,h) -> Witness:
    """Worst raw risk over arbitrary temporal laws with the given silence bound."""
    n = _profile(counts)
    v = checked(h)
    J = len(n)
    if J>=len(v):
        raise ValueError("envelope does not cover design")
    w = np.diff(np.r_[0.,1./n])
    best = None
    for c in (0.,v[J]):
        # F_1 is fixed at p*(1-c). The other F_j saturate at 1/2
        # in increasing order of j as p grows. Only nonzero jumps matter.
        a = v[1:J]-c
        active = (a>.5)&(w[1:]>0)
        t = .5/a[active]
        u = w[1:][active]
        q = a[active]
        quad = c*c-w[0]*(1.-c)**2-w[1:]@(a*a)
        lin = w[0]*(1.-c)+w[1:]@a
        points = np.r_[0.,t,1.]
        x,r = _peak(quad+np.r_[0.,np.cumsum(u*q*q)],
                    lin-np.r_[0.,np.cumsum(u*q)],points[:-1],points[1:])
        r += np.r_[0.,np.cumsum(.25*u)]
        i = int(r.argmax())
        if best is None or r[i]>best[0]:
            best = float(r[i]),float(x[i]),float(c)
    predicted,p,c = best
    z = np.zeros_like(v)
    z[0],z[J] = 1.,c
    if p:
        z[1:J] = np.minimum(.5/p+c,v[1:J])
    else:
        z[1:J] = v[1:J]
    actual = first_risk(n,p,z)
    if abs(predicted-actual.mse)>2.e-10 or np.any(z>v):
        raise ArithmeticError("failed first-hit witness")
    return Witness(actual,z)


def credit_risk(n,fraction,tails) -> Risk:
    """P(Z>=j | eligible) at j=1,...,M; same formula outside stationarity."""
    if not isinstance(n,(int,np.integer)) or n<1 or isinstance(n,bool):
        raise ValueError("positive field count required")
    p = probability(fraction)
    q = checked(np.r_[1.,np.asarray(tails)])[1:]
    mean = p*q.sum()
    second = p*np.dot(q,np.arange(1,2*len(q),2,dtype=float))
    return Risk(p,float(mean),float(max(0.,second-mean*mean)/n))


def return_risk(budget,cap,fraction,silence) -> Risk:
    n = return_count(budget,cap)
    h = checked(silence)
    if len(h)<=cap:
        raise ValueError("insufficient visits")
    q = h[:cap]-h[1:cap+1]
    if np.any(np.diff(q)>1.e-12):
        raise ValueError("stationarity requires convex silence")
    return credit_risk(n,fraction,np.minimum.accumulate(q))


def best_cap(schedule: Plan) -> tuple[int,float]:
    """Minimize a conservative bound on raw stationary return risk in O(B)."""
    h = schedule.minorant
    n = np.full(schedule.budget,schedule.budget//2,dtype=float)
    n[0] = schedule.budget
    bounds = h[1:]**2+(2*np.cumsum(h[:-1])-1.)/n
    j = int(bounds.argmin())
    return j+1,float(bounds[j])


def return_worst(schedule: Plan,cap: int) -> Witness:
    """Supremal raw return risk over stationary fields, via the truncated hull."""
    n = return_count(schedule.budget,cap)
    h = schedule.minorant
    d = schedule.drops
    i = np.arange(1,cap)
    breaks = h[1:cap]-(cap-i)*d[:cap-1]
    # For c=0, retain all nonpositive breaks. For every interior break
    # use the corresponding retained prefix. Ties give the same chord.
    prefix = np.r_[np.count_nonzero(breaks<=0),i[(breaks>0)&(breaks<h[cap])],cap-1]
    c = np.r_[0.,breaks[(breaks>0)&(breaks<h[cap])],h[cap]]
    length = cap-prefix
    area = np.r_[0.,np.cumsum(h[:cap])][prefix]+.5*((length+1)*h[prefix]+(length-1)*c)
    q = 2.*area-1.-(2*cap-1)*c
    p,loss = _peak(c*c-(1.-c)**2/n,q/n)
    j = int(loss.argmax())
    z = h.copy()
    start = int(prefix[j])
    z[start:cap+1] = np.linspace(h[start],c[j],cap-start+1)
    z[cap+1:] = np.maximum(0.,h[cap+1:]-(h[cap]-c[j]))
    actual = return_risk(schedule.budget,cap,p[j],z)
    if (np.any(z>schedule.upper+5.e-12) or np.any(np.diff(z,n=2)<-1.e-11)
            or abs(loss[j]-actual.mse)>5.e-10):
        raise ArithmeticError("failed return witness")
    return Witness(actual,z)
