"""Incidence versus detection ages without extrapolating a censored history.

Each entry is a positive integer first-empty date observed by a common last
date, or -1 for a still active history. Age 0 is included, the empty date
is excluded. Arrival dates are equally weighted. No assumption of future
survival is made.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import exp,expm1,isfinite

import numpy as np
from scipy.special import betaincinv

from .finite import integer


@dataclass(frozen=True)
class Census:
    exposure: float
    exposure_se: float
    fraction_old: float
    old_se: float
    after_loss: float
    post_se: float

    def chance(self,births,window):
        """Poisson starts, given the expected total number in this window."""
        window = integer(window,"window",1,10**14)
        if not isfinite(births) or births<0:
            raise ValueError("nonnegative, finite expected starts required")
        return -expm1(-births*(self.exposure/window))


def estimate(x):
    return x.mean(),x.std(ddof=1)/np.sqrt(len(x))


def ratio(x,y):
    r = x.mean()/y.mean()
    return r,estimate(x-r*y)[1]/y.mean()


class Inventory:
    """Use the joint observations, retaining the within-history covariance."""

    def __init__(self,dates,horizon):
        H = integer(horizon,"horizon",1,10**14)
        t = np.asarray(dates)
        if (t.ndim!=1 or len(t)<2 or t.dtype.kind not in "iu" or
                np.any((t<=0)&(t!=-1)) or np.any(t>H)):
            raise ValueError("expected a sample of positive dates or -1 for censoring")
        self._end = np.where(t==-1,H+1,t.astype(np.int64))
        self._end.setflags(write=False)
        self.horizon = H
        self.n = len(t)

    def alive(self,date):
        return self._end>integer(date,"date",0,self.horizon)

    def census(self,window,old,*,trace=0,decay=None):
        """A trace lasts trace dates after loss. Optional visibility exp(-age/decay)."""
        H = integer(window,"window",1,self.horizon)
        j = integer(old,"age",0,10**14)
        extra = integer(trace,"trace duration",0,10**14)
        duration = np.minimum(self._end+extra,H)
        active = np.minimum(self._end,H)
        if decay is None:
            total = duration.astype(float)
            old_weight = np.maximum(duration-j,0)
            post = duration-active
        else:
            if not isfinite(decay) or not 1.e-12<=decay<=1.e20:
                raise ValueError("unsupported decay time")
            norm = expm1(-1./decay)
            total = np.expm1(-duration/decay)/norm
            old_weight = exp(-j/decay)*np.expm1(-np.maximum(duration-j,0)/decay)/norm
            post = np.exp(-active/decay)*np.expm1(-(duration-active)/decay)/norm
        return Census(*estimate(total),*ratio(old_weight,total),*ratio(post,total))

    def old_lower(self,window,old,alpha=.05):
        """Pointwise one-sided exact binomial bound propagated to unfaded activity."""
        H = integer(window,"window",1,self.horizon)
        j = integer(old,"age",0,10**14)
        if not 0.<alpha<1.:
            raise ValueError("alpha must be between zero and one")
        if j==0:
            return 1.
        if j>=H:
            return 0.
        count = self.alive(H).sum()
        p = betaincinv(count,self.n-count+1,alpha) if count else 0.
        return (H-j)*p/(j+(H-j)*p)

    def half(self,old,*,trace=0,decay=None):
        """First integer window giving >= 50% detections of age >= old in this sample."""
        j = integer(old,"age",0,10**14)
        def enough(h):
            return self.census(h,j,trace=trace,decay=decay).fraction_old>=.5
        if not enough(self.horizon):
            return None
        a,b = 0,self.horizon
        while b-a>1:
            m = (a+b)//2
            if enough(m):
                b = m
            else:
                a = m
        return b
