"""Finite spatial renewal with launch, transport, exclusion and observation.

All coordinates use a single inertial frame, light years and years. Times
are not relative to the observer. The model never targets using knowledge
of a destination's current or future activity.
"""
from __future__ import annotations

import heapq
from collections import Counter
from dataclasses import asdict, dataclass
from math import isfinite

import numpy as np

from .chain import positive
from .finite import integer
from .geometry import Disk, Navigation, Sites
from .profiles import Profile, bank, contains
from .randomness import stream


@dataclass(frozen=True,slots=True)
class Dynamics:
    horizon: float
    origin_rate: float
    launch_rate: float
    speed: float
    reach: float
    neighbors: int
    relic: float=0.
    refractory: float=0.
    anchors: tuple[tuple[float,int],...]=()

    def __post_init__(self):
        positive(self.horizon)
        for x in (self.origin_rate,self.launch_rate,self.reach,self.relic,self.refractory):
            positive(x,zero=True)
        if positive(self.speed)>=1:
            raise ValueError("relay speed must be below c")
        integer(self.neighbors,"neighbors")
        for t,i in self.anchors:
            if positive(t,zero=True)>self.horizon:
                raise ValueError("anchor beyond horizon")
            integer(i,"anchor site",0)

    @classmethod
    def from_dict(cls,data):
        options = data.copy()
        options["anchors"] = tuple(tuple(pair) for pair in options.get("anchors",()))
        return cls(**options)


@dataclass(slots=True)
class Attempt:
    kind: str
    parent: int
    target: int
    depart: float
    arrival: float | None
    outcome: str="flight"
    child: int=-1
    blocked_by: int=-1


@dataclass(frozen=True,slots=True)
class Episode:
    site: int
    ordinal: int
    profile: int
    start: float
    stop: float
    parent: int
    root: int
    depth: int
    via: int


@dataclass
class History:
    sites: Sites
    dynamics: Dynamics
    profiles: tuple[Profile,...]
    seed: int
    episodes: list[Episode]
    attempts: list[Attempt]

    def totals(self) -> dict:
        outcomes = Counter(a.outcome for a in self.attempts)
        roots = Counter(e.root for e in self.episodes)
        end = self.dynamics.horizon
        ended = [e for e in self.episodes if e.stop<=end]
        capped = sum(self.profiles[e.profile].capped for e in ended)
        return dict(sites=len(self.sites),episodes=len(self.episodes),roots=len(roots),
                    distinct_sites=len({e.site for e in self.episodes}),
                    max_depth=max((e.depth for e in self.episodes),default=0),
                    largest_family=max(roots.values(),default=0),
                    active=len(self.episodes)-len(ended),
                    ended=len(ended)-capped,forced_end=capped,
                    attempts=len(self.attempts),outcomes=dict(outcomes),
                    relays=sum(a.kind=="relay" for a in self.attempts),
                    accepted_relays=len(self.episodes)-len(roots))

    def snapshot(self,time: float, observer=(0.,0.,0.), limit: float|None=None,
                 details: bool=False) -> dict:
        """Status by episode and by distinct site at a given reception time.

        Reach of the instrument (limit) is applied to retarded distance.
        Relics of previous episodes may coexist with active successors.
        Negative source times have no activity in this finite simulation.
        """
        if not 0<=positive(time,zero=True)<=self.dynamics.horizon:
            raise ValueError("snapshot time outside run")
        radius = float("inf") if limit is None else positive(limit,zero=True)
        indices = np.fromiter((e.site for e in self.episodes),dtype=np.int64)
        distance = self.sites.lookback(indices,observer,time)
        current,ready,live,then,received,relic,retired = (set() for _ in range(7))
        rows = []
        for i,e in enumerate(self.episodes):
            if e.start>time:
                break
            j = e.site
            now = time-e.start
            visible_time = time-float(distance[i])
            past = visible_time-e.start
            p = self.profiles[e.profile]
            active = time<e.stop
            can_send = active and contains(p.launch,now)
            emitting = active and contains(p.emit,now)
            was_active = e.start<=visible_time<e.stop
            near = bool(distance[i]<=radius)
            signal = near and was_active and contains(p.emit,past)
            trace = (near and bool(p.emit) and
                     e.stop<=visible_time<e.stop+self.dynamics.relic)
            if active:
                current.add(j)
            if can_send:
                ready.add(j)
            if emitting:
                live.add(j)
            if was_active:
                then.add(j)
            if signal:
                received.add(j)
                if not active:
                    retired.add(j)
            if trace:
                relic.add(j)
            if details:
                rows.append(dict(episode=i,site=j,source_time=visible_time,
                                 lookback=float(distance[i]),in_range=near,active=active,
                                 launch=can_send,emitting=emitting,past_active=was_active,
                                 received=signal,relic=trace))
        seen = received | relic
        answer = dict(time=time,active=len(current),launch=len(ready),emitting=len(live),
                      past_active=len(then),received=len(received),relics=len(relic),
                      vacant_relic=len(relic-then),
                      visible=len(seen),received_after_end=len(retired),
                      visible_but_empty=len(seen-current),active_unseen=len(current-seen))
        if details:
            answer["episodes"] = rows
        return answer

    def ledger(self) -> dict:
        return dict(position=self.sites.position.tolist(),velocity=self.sites.velocity.tolist(),
                    profiles=[asdict(p) for p in self.profiles],
                    episodes=[asdict(e) for e in self.episodes],
                    attempts=[asdict(a) for a in self.attempts])


def _departures(profile: Profile, rate: float, rng, start: float, horizon: float):
    """Poisson points along possibly disjoint launch windows, in age order."""
    total = profile.mass
    if not rate or not total:
        return
    n = rng.poisson(rate*total)
    if not n:
        return
    draws = np.sort(total*rng.random(n))
    j = 0
    offset = 0.
    for index,(lo,hi) in enumerate(profile.launch):
        weight = profile.weights[index] if profile.weights else 1.
        bound = offset + (hi-lo)*weight
        while j<n and draws[j]<bound:
            when = start+(lo+(float(draws[j])-offset)/weight)
            if when>horizon:
                return
            if not start+lo<=when<start+hi:
                raise ArithmeticError("launch loses time resolution")
            yield when
            j += 1
        offset = bound
    if j<n:
        raise ArithmeticError("launch outside windows, check floating-point resolution")


def simulate(sites: Sites, dynamics: Dynamics, profiles: tuple[Profile,...],
             seed: int, navigation: Navigation|None=None) -> History:
    """Run a marked point process with nonoverlapping activity per site."""
    d = dynamics
    if not profiles or not all(isinstance(p,Profile) for p in profiles):
        raise ValueError("expected nonempty profile bank")
    if not d.speed>sites.max_speed:
        raise ValueError("relay speed must exceed site speed")
    if navigation is not None:
        if (navigation.sites is not sites or navigation.speed!=d.speed or
            navigation.reach!=d.reach or navigation.neighbors!=d.neighbors):
            raise ValueError("incompatible navigation cache")
    elif d.launch_rate:
        navigation = Navigation(sites,d.speed,d.reach,d.neighbors)
    exogenous = stream(seed,"space","origins")
    n = len(sites)
    aggregate = d.origin_rate*n
    seq = int(stream(seed,"space","episode_key").integers(2**63))
    history = History(sites,d,tuple(profiles),seed,[],[])
    proposals,episodes = history.attempts,history.episodes
    last = np.full(n,-1,dtype=np.int64)
    queue = []

    def schedule(a):
        i = len(proposals)
        proposals.append(a)
        if a.arrival is not None and a.arrival<=d.horizon:
            # Exogenous events win exact ties. Otherwise proposal ID breaks ties.
            priority = {"anchor":0,"origin":1,"relay":2}[a.kind]
            heapq.heappush(queue,(a.arrival,priority,i))

    def next_origin(t):
        if aggregate:
            s = t+exogenous.exponential(1./aggregate)
            if not s>t:
                raise ArithmeticError("origin loses time resolution")
            if s<=d.horizon:
                schedule(Attempt("origin",-1,int(exogenous.integers(n)),s,s))

    for t,j in d.anchors:
        if j>=n:
            raise ValueError("anchor site does not exist")
        schedule(Attempt("anchor",-1,int(j),float(t),float(t)))
    next_origin(0.)
    while queue:
        time,_,via = heapq.heappop(queue)
        a = proposals[via]
        if a.kind=="origin":
            next_origin(time)
        j = a.target
        previous = int(last[j])
        if previous!=-1 and time<episodes[previous].stop+d.refractory:
            a.outcome = "busy" if time<episodes[previous].stop else "refractory"
            a.blocked_by = previous
            continue
        idx = len(episodes)
        number = 0 if previous==-1 else episodes[previous].ordinal+1
        a.child,a.outcome = idx,"accepted"
        parent = a.parent
        root,depth = ((idx,0) if parent==-1 else
                      (episodes[parent].root,episodes[parent].depth+1))
        # Separate randomness by destination and count of prior activations.
        rng = np.random.default_rng([j,number,seq])
        choice = int(rng.integers(len(profiles))) if len(profiles)>1 else 0
        profile = profiles[choice]
        stop = time+profile.duration
        if not time<stop or not isfinite(stop):
            raise ArithmeticError("episode loses time resolution")
        episodes.append(Episode(j,number,choice,time,stop,parent,root,depth,via))
        last[j] = idx
        for depart in _departures(profile,d.launch_rate,rng,time,d.horizon):
            ids,flights = navigation.routes(j,depart)
            if not len(ids):
                schedule(Attempt("relay",idx,-1,depart,None,"unreachable"))
                continue
            pick = int(rng.integers(len(ids)))
            eta = depart+float(flights[pick])
            if not eta>depart or not isfinite(eta):
                raise ArithmeticError("transit loses time resolution")
            schedule(Attempt("relay",idx,int(ids[pick]),depart,eta))
    return history


def simulate_config(config: dict, seed: int) -> History:
    """Run the disk model without converting its coordinates to Python lists."""
    unknown = set(config)-{"disk","dynamics","profiles","observer","limit","times"}
    if unknown:
        raise ValueError(f"unknown fields {sorted(unknown)}")
    disk = Disk(**config["disk"])
    d = Dynamics.from_dict(config["dynamics"])
    return simulate(disk.generate(seed),d,bank(config["profiles"]),seed)


def describe(h: History,config: dict) -> dict:
    d = h.dynamics
    observer = config.get("observer",[0.,0.,0.])
    shots = [h.snapshot(t,observer,config.get("limit")) for t in config.get("times",[d.horizon])]
    return dict(schema="genesis.space.1",seed=h.seed,config=config,totals=h.totals(),snapshots=shots)


def run_config(config: dict, seed: int, compact=False) -> dict:
    h = simulate_config(config,seed)
    info = describe(h,config)
    if not compact:
        info.update(h.ledger())
    return info
