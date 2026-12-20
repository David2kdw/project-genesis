"""D2h. Read the present contrast from unequal numbers of old and new traces."""
from __future__ import annotations

from math import sqrt

import numpy as np

from .orientation import mmse


def third_score(y,a,s):
    """Return current-level estimates with known, unsigned and reversed imbalance."""
    if not 0<abs(a)<1 or s<=0:
        raise ValueError("nonzero interior imbalance and positive variance required")
    avg = y.mean(axis=-1)
    v = (y-avg[...,None])/sqrt(s)
    second = (v*v).mean(axis=-1)
    third = (v*v*v).mean(axis=-1)
    t = np.sqrt(np.maximum(0.,(second-1)/(1-a*a)))
    score = -(a*(1-a*a)/3)*y.shape[-1]*t**3*third
    h = sqrt(s)*t*np.tanh(score)
    return avg-(1+a)*h, avg-a*h, avg+(1-a)*h


def projected(y,a,s):
    """Small-imbalance score with location projection, plus its unadjusted control."""
    if not abs(a)<1 or s<=0:
        raise ValueError("interior imbalance and positive variance required")
    avg = y.mean(axis=-1)
    v = (y-avg[...,None])/sqrt(s)
    t = np.sqrt(np.maximum(0.,((v*v).mean(axis=-1)-1)/(1-a*a)))
    score = a*np.tanh(t[...,None]*v).sum(axis=-1)
    A = t*t
    d = 1-A*mmse(A)
    if np.any(d<=0):
        raise ArithmeticError("nonpositive location information")
    return avg-(1+a)*sqrt(s)*t*np.tanh(score/d),avg-(1+a)*sqrt(s)*t*np.tanh(score)


def logcosh(x):
    """Stable log cosh, dropping the constant log(2) in a difference."""
    v = np.abs(x)
    return v+np.log1p(np.exp(-2*v))


def half_log(x,t,a):
    """Half log odds of positive vs negative change given population mean and unsigned gap."""
    b = np.arctanh(a)+a*t*t
    w = t*x
    return .5*(logcosh(b+w)-logcosh(b-w))-a*w


def oracle(y,mu,radius,a,s):
    """Use population mean and half separation but not time order."""
    t = radius/sqrt(s)
    score = half_log((y-mu[...,None])/sqrt(s),t[...,None],a).sum(axis=-1)
    return mu-(1+a)*radius*np.tanh(score), ((1+a)*radius)**2*(1-np.tanh(score)**2)


def sampler(rng,n,m):
    change = rng.normal(0.,sqrt(2.),size=n)
    times = rng.random((n,m))
    noise = rng.normal(size=(n,m))
    return change,times,noise


def observed(base,a,s):
    d,uniform,noise = base
    source = 4.
    y = source - np.where(uniform<(1+a)/2,0.,d[:,None]) + sqrt(s)*noise
    return y,source-d,source-.5*(1-a)*d,abs(d)*.5
