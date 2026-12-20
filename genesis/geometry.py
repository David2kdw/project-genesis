"""Ballistic world lines and exact retarded times in a Euclidean inertial frame.

World coordinates in light years, coordinate time in years, speeds in c.
An intercept uses the target's ephemeris. It never queries occupancy.
"""
from __future__ import annotations

from collections import OrderedDict
from dataclasses import dataclass

import numpy as np
from scipy.special import gammainc, gammaincinv
from scipy.spatial import cKDTree

from .chain import positive
from .finite import integer
from .randomness import stream


def _dot(a, b):
    return np.einsum("...i,...i->...",a,b)


def intercept(offset, velocity, speed):
    """Nonnegative solution to |offset+velocity*dt| = speed*dt.

    Supports vectors with shape (..., 3). Requires faster travel than
    target speed. Rationalize the root when the dot product is negative.
    """
    speed = positive(speed)
    r,v = np.asarray(offset,float),np.asarray(velocity,float)
    if (r.shape[-1:]!=(3,) or v.shape[-1:]!=(3,) or
        not np.isfinite(r).all() or not np.isfinite(v).all()):
        raise ValueError("expected finite Cartesian vectors of dimension 3")
    a = speed**2-_dot(v,v)
    if np.any(a<=0):
        raise ValueError("travel must be faster than every target")
    s = _dot(r,r)
    u = _dot(r,v)
    root = np.sqrt(u*u+a*s)
    stable = s/np.where(u<0,root-u,1.)
    return np.where(u<0,stable,(root+u)/a)


@dataclass(frozen=True)
class Disk:
    """Synthetic locations, with optional fixed-speed isotropic drift."""

    sites: int
    radius: float=50000.
    radial_scale: float=8150.
    height: float=520.
    drift: float=0.

    def __post_init__(self):
        integer(self.sites,"sites")
        positive(self.radius)
        positive(self.radial_scale)
        positive(self.height,zero=True)
        if positive(self.drift,zero=True)>=1:
            raise ValueError("drift must be subluminal")

    def generate(self, seed: int) -> Sites:
        rng = stream(seed,"space","disk")
        norm = gammainc(2,self.radius/self.radial_scale)
        r = self.radial_scale*gammaincinv(2,norm*rng.random(self.sites))
        theta = rng.uniform(0.,2*np.pi,self.sites)
        z = rng.laplace(0,self.height,self.sites)
        pos = np.column_stack((r*np.cos(theta),r*np.sin(theta),z))
        velocity = None
        if self.drift:
            motion = stream(seed,"space","drift")
            v = motion.normal(size=pos.shape)
            velocity = v*(self.drift/np.linalg.norm(v,axis=1))[:,None]
        return Sites(pos,velocity)


class Sites:
    """Prescribed straight trajectories from positions at time zero."""

    def __init__(self, position, velocity=None):
        p = np.array(position,dtype=float,order="C",copy=True)
        v = np.zeros_like(p) if velocity is None else np.array(velocity,dtype=float,copy=True)
        if (p.ndim!=2 or p.shape[1]!=3 or len(p)==0 or p.shape!=v.shape or
            not np.isfinite(p).all() or not np.isfinite(v).all()):
            raise ValueError("expected nonempty finite (sites,3) coordinates")
        self.max_speed = float(np.sqrt(_dot(v,v).max()))
        if self.max_speed>=1:
            raise ValueError("all sites must be subluminal")
        p.flags.writeable = v.flags.writeable = False
        self.position,self.velocity = p,v

    def __len__(self):
        return len(self.position)

    def at(self, indices, time):
        return self.position[indices]+self.velocity[indices]*np.asarray(time)[...,None]

    def lookback(self, indices, observer, time: float) -> np.ndarray:
        """Light-travel time for reception at time and observer coordinates."""
        point = np.asarray(observer,float)
        if point.shape!=(3,) or not np.isfinite(time):
            raise ValueError("invalid observation")
        r = self.at(indices,time)-point
        return intercept(r,-self.velocity[indices],1.)


class Navigation:
    """Reachable k earliest intercepts, with a spatial index at time zero."""

    def __init__(self, sites: Sites, speed: float, reach: float, neighbors: int):
        self.sites = sites
        if not sites.max_speed<positive(speed)<1.:
            raise ValueError("require maximum site speed < relay speed < 1")
        self.speed = speed
        self.reach = positive(reach,zero=True)
        self.neighbors = integer(neighbors,"neighbors")
        self._index = cKDTree(sites.position)
        self._cache: OrderedDict[int,tuple[np.ndarray,np.ndarray]] = OrderedDict()

    def routes(self, source: int, depart: float) -> tuple[np.ndarray,np.ndarray]:
        """Return site indices and travel times. Ties go to lower site IDs."""
        if source in self._cache:
            self._cache.move_to_end(source)
            return self._cache[source]
        sites = self.sites
        start = sites.at(source,depart)
        # For any reachable target, its displacement since time zero is
        # at most u_max * (depart + reach / speed). This is a superset.
        radius = self.reach + sites.max_speed*(depart+self.reach/self.speed)
        tol = 16*np.finfo(float).eps*(np.linalg.norm(start)+radius+1)
        indices = np.asarray(self._index.query_ball_point(start,radius+tol),dtype=np.int64)
        indices = indices[indices!=source]
        if sites.max_speed:
            flight = intercept(sites.at(indices,depart)-start,sites.velocity[indices],self.speed)
        else:
            delta = sites.position[indices]-start
            flight = np.sqrt(_dot(delta,delta))/self.speed
        ok = (flight>0)&(flight<=self.reach/self.speed)
        dest,dt = indices[ok],flight[ok]
        order = np.lexsort((dest,dt))[:self.neighbors]
        dest,dt = dest[order],dt[order]
        dest.flags.writeable = dt.flags.writeable = False
        if not sites.max_speed and self.neighbors<=256:
            if len(self._cache)>=32768:
                self._cache.popitem(last=False)
            self._cache[source] = dest,dt
        return dest,dt
