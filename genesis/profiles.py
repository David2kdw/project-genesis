"""Episode templates. Durations and interval endpoints use local age in years."""
from __future__ import annotations

from dataclasses import dataclass
from math import fsum

import numpy as np

from .chain import positive
from .finite import integer

Windows = tuple[tuple[float,float], ...]


def contains(windows: Windows, age: float) -> bool:
    for lo,hi in windows:
        if age < hi:
            return age >= lo
    return False


def width(windows: Windows) -> float:
    return fsum(hi-lo for lo,hi in windows)


def ranges(sequence, dt: float) -> Windows:
    """Convert a binary series to disjoint half-open intervals."""
    edges = np.diff(np.asarray(sequence,dtype="i1"),prepend=0,append=0)
    return tuple((float(i)*dt,float(j)*dt) for i,j in
                 zip(np.flatnonzero(edges==1),np.flatnonzero(edges==-1)))


@dataclass(frozen=True,slots=True)
class Profile:
    duration: float
    launch: Windows
    emit: Windows
    capped: bool=False
    weights: tuple[float,...]=()

    @property
    def mass(self):
        if not self.weights:
            return width(self.launch)
        return fsum(w*(b-a) for (a,b),w in zip(self.launch,self.weights))

    def __post_init__(self):
        positive(self.duration)
        if not isinstance(self.capped,bool):
            raise ValueError("capped must be a boolean")
        if self.weights:
            if len(self.weights)!=len(self.launch):
                raise ValueError("one intensity weight required per launch interval")
            for w in self.weights:
                positive(w)
        for windows in (self.launch,self.emit):
            last = 0.
            for start,stop in windows:
                positive(start,zero=True)
                positive(stop)
                if not last<=start<stop<=self.duration:
                    raise ValueError("require ordered disjoint windows inside the lifetime")
                last = stop

    @classmethod
    def from_dict(cls,data):
        info = data.copy()
        for key in ("launch","emit"):
            value = info.get(key,[(0.,info["duration"])])
            info[key] = tuple(tuple(pair) for pair in value)
        if "weights" in info:
            info["weights"] = tuple(info["weights"])
        return cls(**info)


def bridge(data, step_years: float, window: int, thresholds: dict,
           launch: str, emit: str, capacity: int | None=None) -> tuple[Profile,...]:
    """One-way coupling. End-of-step scores can affect only subsequent ages."""
    from .measure import classify,windows
    dt = positive(step_years)
    if (np.any(data["n"][0]<=0) or not np.array_equal(data["n"][1:],data["next_n"][:-1])
            or np.any((data["n"]==0)&(data["next_n"]>0))):
        raise ValueError("expected one initially occupied episode, without reseeding")
    eligible = classify(*windows(data,window),thresholds)
    active = data["n"]>0

    def gate(label):
        if label=="all":
            return active
        if label=="none":
            return np.zeros_like(active)
        if label not in eligible:
            raise ValueError(f"unknown eligibility label {label}")
        ready = np.zeros_like(active)
        ready[1:] = eligible[label][:-1] & active[1:]
        return ready

    send = gate("all" if launch=="load" else launch)
    visible = gate(emit)
    output = []
    if launch=="load":
        integer(capacity,"capacity")
        if np.any(data["n"]>capacity):
            raise ValueError("entry population exceeds capacity")
    for j,n in enumerate(active.sum(axis=0)):
        weights = ()
        if launch=="load":
            counts = data["n"][:n,j]
            cuts = [0,*(np.flatnonzero(np.diff(counts))+1).tolist(),int(n)]
            windows_out = tuple((a*dt,b*dt) for a,b in zip(cuts,cuts[1:]))
            weights = tuple(float(x)/capacity for x in counts[cuts[:-1]])
        else:
            windows_out = ranges(send[:,j],dt)
        output.append(Profile(float(n)*dt,windows_out,ranges(visible[:,j],dt),
                              bool(data["next_n"][-1,j]>0),weights))
    return tuple(output)


def from_cohorts(habitat, steps, step_years, count, seed, window, thresholds,
                 launch="PM", emit="M", arm="main"):
    """Sample uniform, reusable empirical age profiles, indexed by batch member."""
    from .cohorts import Cohorts
    from .policies import Habitat
    h = Habitat.from_dict(habitat)
    if (h.initial==0 or h.seed_probability or h.disaster or
            any(c.reset for c in h.schedule)):
        raise ValueError("use a single occupied cohort episode with no restarts or resets")
    sim = Cohorts(h,seed,count,arm)
    data = {key:np.empty((integer(steps,"steps"),count)) for key in
            ("n","next_n","cue_gain","record_effect","record_gain","deep_effect")}
    for t in range(steps):
        row = sim.step().values
        for key,a in data.items():
            a[t] = row[key]
    return bridge(data,step_years,window,thresholds,launch,emit,h.capacity)


def bank(config) -> tuple[Profile,...]:
    """Accept explicit equally weighted templates or a cohort generator."""
    data = config.copy()
    kind = data.pop("kind")
    if kind=="cohorts":
        return from_cohorts(**data)
    if kind=="templates" and set(data)=={"items"} and data["items"]:
        return tuple(Profile.from_dict(item) for item in data["items"])
    raise ValueError("choose cohorts or templates with a nonempty items array")
