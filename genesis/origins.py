"""Deterministic calculation of relative sizes of established origins in G1-G2."""
from __future__ import annotations

from dataclasses import dataclass
from math import exp, log

import numpy as np
from scipy.integrate import trapezoid
from scipy.signal import lfilter

from .assembly import Scheme
from .finite import integer
from .recovery import Retention


@dataclass
class Transform:
    axis: np.ndarray        # log transform argument
    # Last dimension 0=one minus Laplace, 1=first weighted, 2=second weighted.
    lineage: np.ndarray     # [point,first blank/valid,component]
    intensity: np.ndarray   # [point,route,component], ordered as Scheme.means
    phi: np.ndarray         # Laplace transform of combined amplitude D


def _lag(data, step, rate):
    """Convolve on log coordinates with rate, rate^2, ... at whole generations."""
    out = np.zeros_like(data)
    out[step:] = lfilter([rate],np.r_[1.,np.zeros(step-1),-rate],data[:-step],axis=0)
    return out


def transform(rule: Scheme, *, low=32., high=76., step=2, center=0., retain=1.):
    """Laplace data on the positive axis, per-generation log increment subdivided."""
    step = integer(step,"log grid subdivisions",1,128)
    stock = Retention(rule,retain)
    rho,_,h = stock.perron()
    if not (4.<=low<=120. and 4.<=high<=500.):
        raise ValueError("invalid log integration range")
    delta = log(rho)/step
    if (low+high)/delta > 1.e6:
        raise ValueError("growth too close to criticality for this implementation")
    if not -low<=center<=high:
        raise ValueError("center outside transform range")
    axis = center+np.arange(-int(np.ceil((low+center)/delta)),
                            int(np.ceil((high-center)/delta))+1)*delta
    # Advance all phases of the recurrence. At the lower end u=E[1-exp(-tH)]
    # is t*h to first order. Keeping u directly avoids subtracting from unity.
    a = np.zeros((len(axis),2,3))
    a[:step,:,0] = a[:step,:,1] = np.exp(axis[:step,None])*h
    law = rule.tickets(True)
    r0,r1 = (1.-law[:2,0]).tolist()
    t0,t1 = law[:2,2].tolist()
    loc = rule.local
    t0,t1 = stock.pair*t0,stock.pair*t1
    for i in range(step,len(axis)):
        u,v,w = a[i-step,0]
        q,y,z = a[i-step,1]
        x = u+loc*(q-u)
        m = v+loc*(y-v)
        s = w+loc*(z-w)
        x,m,s = stock.pair*x,stock.pair*m,stock.pair*s
        av = u*(1-x)
        first = v*(1-x)-u*m
        second = w*(1-x)-u*s+2*v*m
        a[i,0] = r0*x+t0*av,r0*m+t0*first,r0*s+t0*second
        a[i,1] = r1*x+t1*av,r1*m+t1*first,r1*s+t1*second
    shared = _lag(a,step,rule.success)
    ordered = rule.writer*rule.reader
    mix = loc*rule.keep
    direct = shared[:,0]*(rule.simultaneous*ordered+rule.linked)
    read = _lag(shared[:,0],step,retain*rule.reader_blank)*ordered
    write = _lag((1-mix)*shared[:,0]+mix*shared[:,1],step,retain*rule.g)*ordered
    intensity = np.stack([direct,read,write],axis=1)/rule.d
    if not np.isfinite(intensity).all() or intensity.min() < -1.e-10:
        raise ArithmeticError("unphysical transform")
    return Transform(axis,a,intensity,np.exp(-intensity[:,:,0].sum(axis=1)))


def weights(rule: Scheme, **kwargs):
    """Unconditional probabilities. Return zero for each share on no establishment."""
    data = transform(rule,**kwargs)
    phi,axis = data.phi,data.axis
    u,v,w = data.intensity.sum(axis=1).T
    direct,read,write = trapezoid(phi[:,None]*data.intensity[:,:,1],x=axis,axis=0)
    same = trapezoid(phi*w,x=axis)
    distinct = trapezoid(phi*v*v,x=axis)
    repeated = trapezoid(phi*w*w,x=axis)/6
    rate = Retention(rule,kwargs.get("retain",1.)).rate()
    miss = exp(-rate)
    omitted = max(0.,1.-phi[0])+max(0.,phi[-1]-miss)
    return dict(share_simultaneous=direct,share_reader=read,share_writer=write,
                share_total=direct+read+write,one_pair=same,distinct=distinct,
                repeated=repeated,lower=1-phi[0],upper=phi[-1]-miss,
                probability_gap=direct+read+write-(1-miss),
                partition_gap=distinct+same-(1.-miss),
                outside_distinct=rate*omitted/np.e,
                outside_repeated=(27/6)*np.exp(-3.)*rate*omitted)
