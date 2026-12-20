"""D1 trajectory geometry. Pure operations. Time unit is a fifth of a second."""
from __future__ import annotations

from dataclasses import dataclass
import io

import numpy as np

# Valentini et al. (2021), constants.R, BLX1...BLY2 divided by 10^5.
SITES = np.array([[51.856616,-1.284057],[51.782818,-1.317334]])
HZ = 5
A = 6378137.
E2 = 1-(1-1/298.257223563)**2


def ecef(ll):
    """WGS84 ellipsoid, height set to zero."""
    phi,lam = np.deg2rad(ll).T
    n = A/np.sqrt(1-E2*np.sin(phi)**2)
    return np.stack((n*np.cos(phi)*np.cos(lam), n*np.cos(phi)*np.sin(lam),
                     n*(1-E2)*np.sin(phi)),axis=-1)


def local(ll):
    center = SITES.mean(axis=0)
    phi,lam = np.deg2rad(center)
    east = [-np.sin(lam),np.cos(lam),0.]
    north = [-np.sin(phi)*np.cos(lam),-np.sin(phi)*np.sin(lam),np.cos(phi)]
    return (ecef(ll)-ecef(center))@np.array([east,north]).T


START,HOME = local(SITES)
DIST = np.linalg.norm(START-HOME)


class Unusable(ValueError):
    """One failed quality check on a well-formed recording."""


def norm(x):
    return np.hypot(x[...,0],x[...,1])


@dataclass(frozen=True)
class Track:
    time: np.ndarray
    pos: np.ndarray

    @classmethod
    def parse(cls,data):
        # Unix and classic Mac line endings occur in this corpus.
        if b"\r" in data:
            data = data.replace(b"\r\n",b"\n").replace(b"\r",b"\n")
        # The source includes incomplete terminal fragments after landing.
        data = data.rstrip()
        before,_,last = data.rpartition(b"\n")
        if last.count(b",")<2 or last.endswith(b","):
            data = before
        if not data:
            raise Unusable("malformed")
        a = np.loadtxt(io.BytesIO(data),delimiter=",",ndmin=2)
        if a.shape[1]!=3 or not np.isfinite(a).all():
            raise Unusable("malformed")
        times = a[:,2]*HZ
        ticks = np.rint(times).astype(np.int64)
        if np.abs(times-ticks).max()>HZ*.002+1.e-7 or np.ptp(ticks)>HZ*86400:
            raise Unusable("clock")
        if np.any(np.diff(ticks)<=0):
            index = np.sort(np.unique(ticks,return_index=True)[1])
            ticks,a = ticks[index],a[index]
            if np.any(np.diff(ticks)<=0):
                raise Unusable("order")
        return cls(ticks,local(a[:,:2]))

    def sample(self,grid):
        return np.column_stack([np.interp(grid,self.time,axis) for axis in self.pos.T])

    def trim(self,start=250,end=200):
        """Last in launch zone before first in home zone. Keep both boundaries."""
        arrives = np.flatnonzero(norm(self.pos-HOME)<=end)
        if not len(arrives):
            raise Unusable("arrival")
        high = int(arrives[0])
        leaves = np.flatnonzero(norm(self.pos[:high]-START)<=start)
        if not len(leaves):
            raise Unusable("departure")
        low = int(leaves[-1])
        seg = Track(self.time[low:high+1],self.pos[low:high+1])
        if np.diff(seg.time).max()>15*HZ:
            raise Unusable("gap")
        if norm(seg.pos).max()>30000:
            raise Unusable("range")
        points = seg.sample(np.arange(seg.time[0],seg.time[-1]+1,HZ))
        if len(points)<2 or norm(np.diff(points,axis=0)).max()>80:
            raise Unusable("speed")
        return seg


def separation(tracks):
    if len(tracks)==1:
        return 0.,0.
    x,y = tracks
    lo = max(x.time[0],y.time[0])
    hi = min(x.time[-1],y.time[-1])
    if hi-lo<60*HZ:
        raise Unusable("overlap")
    t = np.arange(lo,hi+1)
    dist = norm(x.sample(t)-y.sample(t))
    return dist.mean(),dist.max()


def synchronized(tracks,stride=5):
    """Common observation grid plus start/end knots for both trajectories.

    Each real segment is extended by a straight line from START and to HOME
    over one tick, held at the common positions outside that interval. Keep
    the observed points at the two zone crossings even on coarser grids.
    """
    a,b = min(x.time[0] for x in tracks),max(x.time[-1] for x in tracks)
    knots = np.array([[x.time[0]-1,x.time[0],x.time[-1],x.time[-1]+1] for x in tracks])
    grid = np.union1d(np.arange(a,b+1,stride),knots)
    result = []
    for x in tracks:
        y = x.sample(grid)
        y[grid<x.time[0]] = START
        y[grid>x.time[-1]] = HOME
        result.append(y)
    return grid,np.array(result)


def aligned(tracks,stride=5):
    return synchronized(tracks,stride)[1]


def length(path):
    return norm(np.diff(path,axis=-2)).sum(axis=-1)


def scores(paths):
    if paths.shape[0] not in (1,2):
        raise ValueError("expected a solo or pair")
    if not np.all(paths[:,0]==START) or not np.all(paths[:,-1]==HOME):
        raise ValueError("need common endpoints")
    d = length(paths)
    c = length(paths.mean(axis=0))
    L = d.mean()
    gamma = 1-c/L
    delta = (d[-1]-d[0])/(2*L)
    individual = np.mean(DIST/d)
    center = DIST/c
    # Equivalent forms, including the single-path case.
    if (abs(individual-DIST/L/(1-delta**2))>1.e-10 or
            abs(center-DIST/L/(1-gamma))>1.e-10 or
            min(gamma,1-individual,1-center)<-1.e-11):
        raise ArithmeticError("aggregation identity failed")
    return dict(individual=individual,center=center,delta2=delta**2,cancellation=gamma)


def arclength(path,count=101):
    d = np.r_[0,norm(np.diff(path,axis=0)).cumsum()]
    if d[-1]<=0 or count<2:
        raise ValueError("positive path length and at least two samples required")
    keep = np.r_[True,np.diff(d)>0]
    return Track(d[keep],path[keep]).sample(np.linspace(0,d[-1],count))
