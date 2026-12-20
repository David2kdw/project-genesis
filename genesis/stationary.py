"""Bounds on a fixed binary quench using a finite tree up to first return.

No floating point enters the certificate. Powers are exponentiated stocks, not
energies. The upper control can retire at any time to zero-work maintenance.
See docs/theory/stationary.md for the relaxation and proof.
"""
from __future__ import annotations

from fractions import Fraction as Q
from math import lcm

from .finite import integer


def _floor(x_num,x_den,thresholds):
    """Largest t with stock >= c**(-t) using integer comparisons."""
    lo,hi=0,len(thresholds)
    while hi>lo+1:
        j=(lo+hi)//2
        a,b=thresholds[j]
        if x_num*b>=x_den*a:
            lo=j
        else:
            hi=j
    return lo


def _powers(x,n):
    values=[1]
    for _ in range(n):
        values.append(values[-1]*x)
    return values


def excursion(cap,c,p,left,right,depth,*,upper=True):
    """Exact upper on all normalized settings in [left,right] or lower at a point.

    A fixed setting uses net factors 2*c*setting and 2*c*(1-setting).
    It has to be affordable even on the less favorable output. The upper
    also covers reversed assignments and optional permanent retirement.
    Returns (rational duration bound, explored nodes, envelope iterations).
    """
    cap,c,p,left,right=map(Q,(cap,c,p,left,right))
    m=integer(depth,"excursion depth")
    if cap<1 or not 0<c<1 or not Q(1,2)<=p<1 or not Q(1,2)<=left<=right<1:
        raise ValueError("invalid closed interval, probabilities, cost or stock")
    if not upper and left!=right:
        raise ValueError("lower bound needs a fixed setting")
    # Replace the two factors separately by their maxima on the subinterval.
    gain,loss=2*c*right,2*c*(1-left)
    u,v=cap.as_integer_ratio()
    scale=lcm(gain.denominator,loss.denominator)
    hi,lo=int(scale*gain),int(scale*loss)
    # Thresholds for zero-work maintenance from any intermediate stock.
    thresholds=[]
    y=Q(1)
    while y<=cap:
        thresholds.append(y.as_integer_ratio())
        y/=c
    if upper and m<len(thresholds):
        raise ValueError("depth must exceed the store's zero-work duration")
    hg,lg,sc=(_powers(w,m) for w in (hi,lo,scale))
    # r=-2 resets at full (the upper also resets an unfinished excursion).
    # r=-1 allows a continuation plus a possible early retirement.
    layers=[]
    seen={0}
    count=0
    for t in range(m+1):
        child=set()
        layer=[]
        for j in sorted(seen):
            a,b=u*hg[j]*lg[t-j],v*sc[t]
            redeem=_floor(a,b,thresholds)
            if t and a*v>=b*u:
                code=-2
            elif a*lo<b*scale:
                code=redeem
            elif t==m:
                code=-2 if upper else 0
            else:
                code=-1
                child.update((j,j+1))
            layer.append((j,code,redeem))
        count+=len(layer)
        layers.append(layer)
        seen=child
        if not seen:
            break
    # Each candidate rule on the truncated excursion has value r+q*B at
    # reset value B. The maximizing pair (r,q) can be computed backwards.
    num,den=p.as_integer_ratio()
    maximum=Q(len(thresholds)-1 if upper else 0)
    passes=0
    while True:
        passes+=1
        prev={}
        power=1
        for layer in reversed(layers):
            current={}
            for j,code,redeem in layer:
                if code>=0:
                    r,q=power*code,0
                elif code==-2:
                    r,q=0,power
                else:
                    h,f=prev[j+1],prev[j]
                    r=power+num*h[0]+(den-num)*f[0]
                    q=num*h[1]+(den-num)*f[1]
                    if upper and (power*redeem-r)*maximum.denominator>q*maximum.numerator:
                        r,q=power*redeem,0
                current[j]=r,q
            prev=current
            power*=den
        r,q=prev[0]
        probden=power//den
        if q>=probden:
            if upper:
                raise ArithmeticError("positive termination probability required")
            # This truncated lower scheme counted no definitive failure.
            raise ValueError("lower depth does not reach a nonreturn branch")
        bound=Q(r,probden-q)
        if not upper or bound==maximum:
            return bound,count,passes
        if bound<maximum:
            raise ArithmeticError("the renewal envelope must improve monotonically")
        maximum=bound
