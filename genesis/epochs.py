"""Estimate a present contrast from independently tagged records at two epochs.

The time posterior is +1 for certainly old, -1 for certainly current, and
zero if uninformative. Timestamps are independent conditional on reports.
Changing the common origin of recorded contrasts should translate every
estimate by the same amount. The oracle alone has access to the true
unordered levels. It is a benchmark, never an input to the data-only rule.
"""
from __future__ import annotations

import numpy as np


def _check(values, confidence, noise):
    y,h = np.asarray(values,dtype=float),np.asarray(confidence,dtype=float)
    if y.shape!=h.shape or y.ndim==0 or y.shape[-1]==0:
        raise ValueError("give one time confidence per observation")
    if not np.isfinite(y).all() or not np.isfinite(h).all() or np.any(np.abs(h)>1):
        raise ValueError("nonfinite measurement or invalid confidence")
    if not np.isfinite(noise) or noise<=0:
        raise ValueError("need a positive measurement variance")
    return y,h


def linear(values, confidence, noise):
    """Minimum conditional MSE among linear combinations summing to one."""
    y,h = _check(values,confidence,noise)
    w = 1/(noise+.5*(1-h*h))
    u = w*h
    diff = np.sum(u*(1+h),axis=-1,keepdims=True)
    total = np.sum(w+u,axis=-1,keepdims=True)
    f = w*(2+diff-total*h)
    return np.sum(f*y,axis=-1)/np.sum(f,axis=-1)


def _orient(y,h,s,center,radius):
    x = (y-np.expand_dims(center,-1))*(np.expand_dims(radius,-1)/s)
    if np.all((h==0)|(np.abs(h)==1)):
        score = np.sum(h*x,axis=-1)
    elif np.all(np.abs(h)<1):
        score = np.sum(np.arctanh(h*np.tanh(x)),axis=-1)
    else:
        exact = np.abs(h)==1
        term = h*x
        term[~exact] = np.arctanh(h[~exact]*np.tanh(x[~exact]))
        score = np.sum(term,axis=-1)
    return center-radius*np.tanh(score)


def orient(values, confidence, noise, *, center, radius):
    """Posterior mean if given the true midpoint and unsigned half-separation."""
    y,h = _check(values,confidence,noise)
    if np.any(np.asarray(radius)<0) or not np.isfinite(radius).all() or not np.isfinite(center).all():
        raise ValueError("invalid unordered levels")
    return _orient(y,h,noise,np.asarray(center),np.asarray(radius))


def moments(values, confidence, noise):
    """Use the records to infer midpoint and half-gap, then read their time order."""
    y,h = _check(values,confidence,noise)
    center = np.mean(y,axis=-1)
    v = np.mean((y-center[...,None])**2,axis=-1)
    radius = np.sqrt(np.maximum(0.,v-noise))
    return _orient(y,h,noise,center,radius)


def finite(values, confidence, noise):
    """Exact mask sum for one small archive (at most 20 records).

    Return the equivariant minimax estimate of the current contrast and
    variance of its error conditional on the centered data and age reports.
    Uses the N(0,2) common change, additive normal noise of variance `noise`
    and independent posterior old probabilities (1+confidence)/2. A common
    unknown level is never estimated from a level prior.
    """
    y,h = _check(values, confidence, noise)
    if y.ndim!=1 or len(y)>20:
        raise ValueError("exact finite reader requires one archive with 1 to 20 records")
    n = len(y)
    center = y.mean()
    r = y-center
    p = .5*(1+h)
    ix = np.flatnonzero((p>0)&(p<1))
    seq = np.arange(1<<len(ix),dtype=np.uint32)
    mask = ((seq[:,None]>>np.arange(len(ix),dtype=np.uint32))&1).astype(float)
    k = (mask.sum(axis=1)+np.count_nonzero(p==1))/n
    t = (mask @ r[ix])+r[p==1].sum()
    q = n*k*(1-k)+noise/2
    a = p[ix]
    # The log weights can share a constant independent of the mask.
    logw = mask @ (np.log(a)-np.log1p(-a))-.5*np.log(q)+.5*t*t/(noise*q)
    w = np.exp(logw-logw.max())
    w /= w.sum()
    diff = k*t/q
    shift = w @ diff
    v = noise/n+w @ ((diff-shift)**2+k*k*noise/q)
    return float(center-shift),float(v)
