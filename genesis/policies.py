"""Configurable synthetic response rules for the finite cohort experiments."""
from __future__ import annotations

import json
from dataclasses import asdict,dataclass
from pathlib import Path

import numpy as np

from .chain import positive
from .finite import integer
from .records import Rule,probability

BASES=("coin","cue","inverse","plus","minus")
READS=("normal","off","latest","other")


@dataclass(frozen=True, slots=True)
class Change:
    """Scheduled changes take effect before the stated renewal step."""
    start: int
    duration: int=1
    reset: bool=False
    wipe: bool=False
    reverse: bool=False
    read: str | None=None
    switch: float | None=None
    cue: float | None=None
    access: float | None=None

    def __post_init__(self):
        integer(self.start,"intervention step",0)
        integer(self.duration,"duration")
        if not all(isinstance(x,bool) for x in (self.reset,self.wipe,self.reverse)):
            raise ValueError("reset, wipe and reverse must be boolean")
        if self.read is not None and self.read not in READS:
            raise ValueError("unknown reading intervention")
        for x in [self.switch,self.cue,self.access]:
            if x is not None:
                probability(x)

    @property
    def stop(self):
        return self.start+self.duration


@dataclass(frozen=True, slots=True)
class Habitat:
    """A closed set of configurable rules. No parameters are estimates."""
    rule: Rule=Rule(depth=3)
    capacity: int=128
    contexts: int=4
    clock: str="visits"
    order: str="random"
    bases: tuple[str,...]=("coin","cue","inverse")
    strategies: tuple[float,...]=(-1.,-.75,-.5,-.25,0.,.25,.5,.75,1.)
    mutation_base: float=.01
    mutation_record: float=.025
    sensor_cost: float=.03
    record_cost: float=.015
    founding_base: str="coin"
    founding_x: float=0.
    initial: int=16
    seed_probability: float=0.
    seed_count: int=1
    disaster: float=0.
    erosion: float=0.
    read: str="normal"
    schedule: tuple[Change,...]=()

    def __post_init__(self):
        if not isinstance(self.rule,Rule):
            raise ValueError("rule should be a Rule")
        integer(self.capacity,"capacity",1,10**8)
        integer(self.contexts,"contexts",1,10000)
        integer(self.rule.depth,"depth",1,1000)
        if self.clock not in ("visits","steps") or self.order not in ("random","cycle"):
            raise ValueError("unknown clock or context order")
        if self.read not in READS:
            raise ValueError("unknown reading mode")
        for p in [self.mutation_base,self.mutation_record,self.seed_probability,
                  self.disaster,self.erosion]:
            probability(p)
        for c in (self.sensor_cost,self.record_cost):
            if positive(c,zero=True)>100:
                raise ValueError("cost too large to evaluate")
        if self.rule.high>1.e9 or self.rule.low<1.e-12:
            raise ValueError("yields exceed finite simulation precision range")
        if not isinstance(self.bases,tuple) or not self.bases or any(x not in BASES for x in self.bases):
            raise ValueError("invalid tuple of base response strategies")
        if len(self.bases)!=len(set(self.bases)) or self.founding_base not in self.bases:
            raise ValueError("invalid or repeated founder/base strategy")
        xs=self.strategies
        if not isinstance(xs,tuple) or not xs or len(xs)>101 or any(
                isinstance(x,(bool,str)) or not -1.<=x<=1. for x in xs):
            raise ValueError("expected a tuple of reliance values from -1 to 1")
        if xs!=tuple(sorted(set(xs))):
            raise ValueError("reliance values must be distinct and increasing")
        if isinstance(self.founding_x,bool) or self.founding_x not in xs:
            raise ValueError("founding reliance must be on the grid")
        integer(self.initial,"initial count",0,self.capacity)
        integer(self.seed_count,"seeding count",1,self.capacity)
        if not isinstance(self.schedule,tuple) or not all(isinstance(c,Change) for c in self.schedule):
            raise ValueError("invalid intervention schedule")
        if self.contexts==1 and (self.read=="other" or any(c.read=="other" for c in self.schedule)):
            raise ValueError("context swap requires multiple contexts")
        for i,c in enumerate(self.schedule):
            for d in self.schedule[:i]:
                if max(c.start,d.start)<min(c.stop,d.stop):
                    for field in ("read","switch","cue","access"):
                        if getattr(c,field) is not None and getattr(d,field) is not None:
                            raise ValueError(f"conflicting changes to {field}")

    @classmethod
    def fixed(cls, rule: Rule, x: float, capacity: int, initial: int, **overrides):
        """The monomorphic one-context limit used to cross-check exact chains."""
        return cls(rule=rule,capacity=capacity,contexts=1,bases=("cue",),strategies=(x,),
                   mutation_base=0.,mutation_record=0.,sensor_cost=0.,record_cost=0.,
                   founding_base="cue",founding_x=x,initial=initial,**overrides)

    @classmethod
    def from_dict(cls, document):
        if not isinstance(document,dict):
            raise ValueError("habitat config must be an object")
        data=document.copy()
        if "rule" in data:
            data["rule"]=Rule(**data["rule"])
        for field in ("bases","strategies"):
            if field in data:
                if not isinstance(data[field],(tuple,list)):
                    raise ValueError(f"expected a list for {field}")
                data[field]=tuple(data[field])
        if "schedule" in data:
            data["schedule"]=tuple(Change(**item) for item in data["schedule"])
        return cls(**data)

    @classmethod
    def load(cls,path):
        return cls.from_dict(json.loads(Path(path).read_text(encoding="utf8")))

    def to_dict(self):
        return asdict(self)

    def at(self,t:int):
        fields=dict(reset=False,wipe=False,reverse=False,read=self.read,
                    switch=self.rule.switch,cue=self.rule.cue,access=1.)
        for c in self.schedule:
            if c.start<=t<c.stop:
                for key in ("read","switch","cue","access"):
                    if getattr(c,key) is not None:
                        fields[key]=getattr(c,key)
                for key in ("reset","wipe","reverse"):
                    fields[key]=fields[key] or getattr(c,key)
        return Change(t,**fields)


class Policies:
    """Finite heritable response repertoire. Mutation does not know the scores."""
    def __init__(self,config:Habitat):
        self.labels=[(b,x) for b in config.bases for x in config.strategies]
        self.size=len(self.labels)
        self.founder=self.labels.index((config.founding_base,config.founding_x))
        base=np.array([b for b,_ in self.labels])
        self.x=np.array([x for _,x in self.labels],dtype=float)
        self.use=abs(self.x)
        self.sense=(base=="cue").astype(float)-(base=="inverse")
        self.fixed=(base=="plus").astype(float)-(base=="minus")
        self.sensor=abs(self.sense)
        self.weight=np.exp(-config.sensor_cost*self.sensor-config.record_cost*self.use)
        nb,nx=len(config.bases),len(config.strategies)
        bases=np.eye(nb)
        if nb>1:
            bases=(1-config.mutation_base)*bases+config.mutation_base*(1-bases)/(nb-1)
        marks=(1.-config.mutation_record)*np.eye(nx)
        for i in range(nx):
            for j in (max(0,i-1),min(i+1,nx-1)):
                marks[i,j]+=config.mutation_record*.5
        self.mutation=np.kron(bases,marks)
        self.mutable=not np.array_equal(self.mutation,np.eye(self.size))

    def baseline(self,orientation,cue):
        """Match probability without using a shared sign, shape worlds x types."""
        return (.5+(cue-.5)*self.sense[None,:]+
                .5*orientation[:,None]*self.fixed[None,:])

    def action(self,base,match,valid):
        """Signed use permits systematic reversal of the reading."""
        return np.clip(base+valid[:,None]*(
            (.5-base)*self.use[None,:]+(match[:,None]-.5)*self.x[None,:]),0.,1.)
