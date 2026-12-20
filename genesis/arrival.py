"""Forward transport of interval endpoints to a stationary observer.

Independent check and attribution of what a snapshot means. No inverse
light-cone equation is used. Units are years and light years with c=1.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .chain import positive
from .space import History


@dataclass(frozen=True)
class Attribution:
    """Episode IDs are indices into history. All maps are keyed by site."""

    active: dict[int,int]
    signals: dict[int,int]
    relics: dict[int,int]
    values: dict

    @property
    def visible(self):
        """Prefer a direct received signal to a relic when both are present."""
        return self.relics | self.signals

    def partition(self,history):
        now = self.active
        seen = self.visible
        roots = [e.root for e in history.episodes]
        active_roots = {roots[i] for i in now.values()}
        attributed = {roots[i] for i in seen.values()}
        same,successor,other,empty,ongoing = 0,0,0,0,0
        for site,i in seen.items():
            ongoing += roots[i] in active_roots
            j = now.get(site)
            if j is None:
                empty += 1
            elif i==j:
                same += 1
            elif roots[i]==roots[j]:
                successor += 1
            else:
                other += 1
        def frac(a,b):
            return a/b if b else ""
        return dict(same=same,successor=successor,other=other,empty=empty,ongoing=ongoing,
                    attributed_roots=len(attributed),active_roots=len(active_roots),
                    common_roots=len(attributed & active_roots),
                    empty_share=frac(empty,len(seen)),same_share=frac(same,len(seen)),
                    ongoing_share=frac(ongoing,len(seen)),
                    jaccard=frac(len(seen)-empty,len(now)+empty))


class Forward:
    """Prepare endpoint arrays once for many snapshots of a completed history."""

    def __init__(self,history: History,observer=(0.,0.,0.),*,delay=True):
        self.history = history
        self.observer = np.array(observer,dtype=float)
        if self.observer.shape!=(3,) or not np.isfinite(self.observer).all():
            raise ValueError("expected a finite stationary observer coordinate")
        self.delay = bool(delay)
        e = history.episodes
        n = len(e)
        ids = np.arange(n,dtype=np.int64)
        self.site = np.fromiter((z.site for z in e),dtype=np.int64,count=n)
        self.start = np.fromiter((z.start for z in e),dtype=float,count=n)
        self.stop = np.fromiter((z.stop for z in e),dtype=float,count=n)
        prof = np.fromiter((z.profile for z in e),dtype=np.int64,count=n)
        self.physical = (ids,self.start,self.stop)
        self.apparent = self._send(*self.physical)
        has_signal = np.array([bool(p.emit) for p in history.profiles])[prof]
        self.echo = self._send(ids[has_signal],self.stop[has_signal],
                               self.stop[has_signal]+history.dynamics.relic)

        def windows(label):
            # Take rows from offset tables so unused profiles cost only
            # their number of windows, not an episode-by-profile matrix.
            sizes = np.array([len(getattr(p,label)) for p in history.profiles],dtype=np.int64)
            edges = np.array([t for p in history.profiles
                              for t in getattr(p,label)],dtype=float).reshape((-1,2))
            counts = sizes[prof]
            events = np.repeat(ids,counts)
            offset = np.cumsum(sizes)-sizes
            j = np.arange(len(events))+np.repeat(offset[prof]-np.cumsum(counts)+counts,counts)
            return events,self.start[events]+edges[j,0],self.start[events]+edges[j,1]

        self.launch = windows("launch")
        self.emit = windows("emit")
        self.received = self._send(*self.emit)

    def _send(self,ids,lo,hi):
        if not self.delay:
            return ids,lo,hi
        sites = self.history.sites
        js = self.site[ids]
        def arrival(t):
            return t+np.linalg.norm(sites.position[js]+sites.velocity[js]*t[:,None]-self.observer,axis=1)
        return ids,arrival(lo),arrival(hi)

    def snapshot(self,time,limit=None):
        h = self.history
        if not 0<=positive(time,zero=True)<=h.dynamics.horizon:
            raise ValueError("time outside run")
        near = None
        if limit is not None:
            radius = positive(limit,zero=True)
            # The arrival map is strictly increasing. Source time >= t-R
            # iff emission at t-R would arrive no later than t.
            pos = h.sites.position[self.site]+h.sites.velocity[self.site]*(time-radius if self.delay else time)
            near = np.linalg.norm(pos-self.observer,axis=1)<=radius

        def select(events,instrument=False):
            ids,start,stop = events
            idx = ids[(start<=time)&(time<stop)]
            if instrument and near is not None:
                idx = idx[near[idx]]
            # Multiple relics at a site choose the latest ending.
            return dict(zip(self.site[idx].tolist(),idx.tolist()))

        current = select(self.physical)
        past = select(self.apparent)
        ready = select(self.launch)
        emitting = select(self.emit)
        signals = select(self.received,True)
        relics = select(self.echo,True)
        visible = signals.keys()|relics.keys()
        values = dict(time=time,active=len(current),launch=len(ready),emitting=len(emitting),
                      past_active=len(past),received=len(signals),relics=len(relics),
                      vacant_relic=len(relics.keys()-past.keys()),
                      visible=len(visible),
                      received_after_end=sum(current.get(j)!=i for j,i in signals.items()),
                      visible_but_empty=len(visible-current.keys()),
                      active_unseen=len(current.keys()-visible))
        return Attribution(current,signals,relics,values)
