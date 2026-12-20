"""Finite evolving cohorts with common environments and inherited records.

The transition never consults the diagnostic comparisons computed afterwards.
One instance advances a fixed batch of independent worlds.
"""
from __future__ import annotations

import copy
from dataclasses import asdict,dataclass,replace

import numpy as np

from .finite import integer
from .policies import Change,Habitat,Policies
from .randomness import stream


def signal(signs,orientation,readout):
    """Probability of matching the current orientation, and presence of a vote."""
    s=signs.sum(axis=1)*orientation
    if readout=="majority":
        return (s>0).astype(float),s!=0
    if readout=="sample":
        n=(signs!=0).sum(axis=1)
        return .5+.5*s/np.maximum(1,n),n!=0
    raise ValueError("unknown readout")


def recruit(rng,total,shares):
    """Draw all labels at once, giving the largest cell the rounding remainder."""
    if shares.shape[1]==1:
        return total[:,None].copy()
    p=shares.copy()
    idx=np.arange(len(p))
    large=p.argmax(axis=1)
    p[idx,large],p[:,-1]=p[:,-1].copy(),p[idx,large].copy()
    sampled=rng.multinomial(total,p)
    sampled[idx,large],sampled[:,-1]=sampled[:,-1].copy(),sampled[idx,large].copy()
    return sampled


def weighted_sum(a,b):
    """One dot product per world."""
    return np.einsum("ij,ij->i",a,b)


def diagnostics(policies,rule,settings,n,counts,base,p,latest,valid,signal_probability):
    """Intervene on reading or the private cue for this action only.

    Hold inherited policies, pre-existing records and energetic charges fixed.
    All reported means are per current carrier, zero on vacant visits.
    """
    a=policies
    divisor=np.maximum(n,1)
    freq=counts/divisor[:,None]
    weighted=freq*a.weight
    change=p-base
    long_change=p-latest
    gate=valid*settings.access
    private=(1-gate[:,None]*a.use)*a.sense
    return dict(reliance=freq@a.use,signed_reliance=freq@a.x,
                sensor=freq@a.sensor,signed_sensor=freq@a.sense,
                private_use=weighted_sum(freq,abs(private)),
                record_use=(freq@a.use)*gate,
                expected_match=weighted_sum(freq,p),
                expected_output=weighted_sum(weighted,rule.low+rule.spread*p),
                cue_gain=rule.spread*(settings.cue-.5)*weighted_sum(weighted,private),
                record_gain=rule.spread*weighted_sum(weighted,change),
                deep_gain=rule.spread*weighted_sum(weighted,long_change),
                record_effect=weighted_sum(freq,abs(change)),
                deep_effect=weighted_sum(freq,abs(long_change)),
                type_concentration=weighted_sum(freq,freq),
                match_if_read=np.where(valid,signal_probability,-1.))


@dataclass(slots=True)
class Frame:
    time: int
    values: dict[str,np.ndarray]
    detail: dict | None=None


class Cohorts:
    """Named independent environment and demographic innovations.

    Batch size is part of a reproducible experiment. Use fork() to create
    conditional replicates with a common past and common external draws.
    """
    def __init__(self,habitat:Habitat,seed:int,worlds:int=1,arm:str="main"):
        self.worlds=integer(worlds,"worlds")
        if self.worlds*habitat.contexts*habitat.rule.depth>10**8:
            raise ValueError("reduce the batch size or number of context entries")
        self.habitat=habitat
        self.policies=Policies(habitat)
        self.seed=seed
        self.t=0
        self.external={key:stream(seed,"habitat",key)
                       for key in ("orientation","context","switch","seed","shock","wipe",
                                   "write","error")}
        self._innovations(arm)
        w,c=self.worlds,habitat.contexts
        self.rows=np.arange(w)
        self.counts=np.zeros((w,self.policies.size),dtype=np.int64)
        self.counts[:,self.policies.founder]=habitat.initial
        self.env=2*self.external["orientation"].integers(0,2,(w,c),dtype=np.int8)-1
        self.records=np.zeros((w,c,habitat.rule.depth),dtype=np.int8)
        # 0 denotes a missing entry. Positive times store t+1.
        self.times=np.zeros_like(self.records,dtype=np.int64)
        self.episode=np.full(w,1 if habitat.initial else 0,dtype=np.int64)

    def _innovations(self,arm):
        if not isinstance(arm,str) or not arm:
            raise ValueError("arm must be a nonempty label")
        self.arm=arm
        self.endogenous={key:stream(self.seed,"cohort",arm,str(self.t),key)
                         for key in ("actions","slots","labels")}

    def fork(self,arm:str,schedule:tuple[Change,...]|None=None):
        """Keep external shocks and prehistory, refresh only endogenous draws."""
        if arm==self.arm:
            raise ValueError("use a distinct arm name for a new fork")
        branch=copy.deepcopy(self)
        branch._innovations(arm)
        if schedule is not None:
            branch.habitat=replace(self.habitat,schedule=schedule)
        return branch

    def _orient(self,settings):
        h=self.habitat
        w=self.worlds
        if h.order=="random":
            context=self.external["context"].integers(0,h.contexts,w)
        else:
            context=np.full(w,self.t%h.contexts,dtype=np.int64)
        # Initial orientations are already fair. Draw on step zero as well
        # to align the streams, but apply only subsequent changes.
        if h.clock=="visits":
            flipped=self.external["switch"].random(w)<settings.switch
            if self.t:
                self.env[self.rows,context]*=np.where(flipped,-1,1).astype(np.int8)
        else:
            flipped=self.external["switch"].random(self.env.shape)<settings.switch
            if self.t:
                self.env[flipped]*=-1
            flipped=flipped[self.rows,context]
        if settings.reverse:
            self.env*=-1
        return context,self.env[self.rows,context],flipped & (self.t>0)

    def step(self, *, measure:bool=True, inspect:int|None=None):
        """Advance all worlds. Optional full account of one of them."""
        if inspect is not None:
            inspect=integer(inspect,"index",0,self.worlds-1)
            measure=True
        h,a,w=self.habitat,self.policies,self.worlds
        exo,local=self.external,self.endogenous
        t=self.t
        settings=h.at(t)
        r=h.rule
        context,env,changed=self._orient(settings)
        reset=(exo["shock"].random(w)<h.disaster)|settings.reset
        wipe=(exo["wipe"].random(w)<h.erosion)|settings.wipe
        # Do not replace a destroyed cohort with seeds during the same step.
        before=self.counts.sum(axis=1)
        seeded=(before==0)&(~reset)&(exo["seed"].random(w)<h.seed_probability)
        self.counts[reset]=0
        self.counts[seeded,a.founder]=h.seed_count
        self.episode[seeded]=t+1
        if np.any(wipe):
            self.records[wipe]=0
            self.times[wipe]=0
        counts=self.counts
        n=counts.sum(axis=1)
        active=n>0
        self.episode[~active]=0
        source=(context+1)%h.contexts if settings.read=="other" else context
        signs=self.records[self.rows,source,:]
        dates=self.times[self.rows,source,:] if measure else None
        available=signs[:,:1] if settings.read=="latest" else signs
        f,valid=signal(available,env,r.readout)
        if settings.read=="off":
            valid[:]=False
        base=a.baseline(env,settings.cue)
        match=a.action(base,f,valid*settings.access)
        good=local["actions"].binomial(counts,match)
        positive=good*r.high*a.weight
        negative=(counts-good)*r.low*a.weight
        intensity=positive+negative
        total=intensity.sum(axis=1)
        filled=-np.expm1(-total/h.capacity)
        new_n=local["slots"].binomial(h.capacity,filled)
        if a.size==1:
            new=new_n[:,None]
        else:
            shares=intensity/np.where(active,total,1.)[:,None]
            if a.mutable:
                shares=shares@a.mutation
            if inspect is not None:
                sample_shares=shares[inspect].copy()
            new=recruit(local["labels"],new_n,shares)
        # The draw depends on action intensities, independent of slot outcomes
        # given the realized actions, even for a cohort that fails to renew.
        correct=good.sum(axis=1)
        if r.write=="output":
            write_p=positive.sum(axis=1)/np.where(active,total,1.)
        elif r.write=="uniform":
            write_p=correct/np.maximum(1,n)
        else:
            write_p=np.full(w,float(r.write=="external"))
        written=exo["write"].random(w)<write_p
        error=exo["error"].random(w)<r.error
        record=np.where(written^error,env,-env).astype(np.int8)
        record[(~active)|(r.write=="off")]=0
        target=(self.rows,context)
        if r.depth>1:
            self.records[target[0],target[1],1:]=self.records[target[0],target[1],:-1]
            self.times[target[0],target[1],1:]=self.times[target[0],target[1],:-1]
        self.records[self.rows,context,0]=record
        self.times[self.rows,context,0]=np.where(record!=0,t+1,0)
        self.counts=new
        self.t+=1

        values=dict(n=n,next_n=new_n,correct=correct,context=context,orientation=env,
                    flipped=changed,reset=reset,wipe=wipe,seeded=seeded,
                    record=record,loss=active&(new_n==0),removed=reset&(before>0),
                    valid=valid,filled=filled,intensity=total)
        detail=None
        if measure:
            one,valid_one=signal(signs[:,:1],env,r.readout)
            latest=(base if settings.read=="off" else a.action(base,one,valid_one*settings.access))
            values.update(diagnostics(a,r,settings,n,counts,base,match,latest,valid,f))
            occupied=dates>0
            values.update(oldest_age=np.where(occupied,t+1-dates,0).max(axis=1),
                          retained=occupied.sum(axis=1),
                          prior_episode=(occupied & (dates<self.episode[:,None])).sum(axis=1),
                          episode_age=np.where(active,t+2-self.episode,0))
        if inspect is not None:
            i=inspect
            if a.size==1:
                sample_shares=np.array([float(active[i])])
            selected=np.flatnonzero((counts[i]>0)|(new[i]>0))
            policy_rows=[dict(index=int(j),base=a.labels[j][0],x=a.labels[j][1],
                              count=int(counts[i,j]),p=float(match[i,j]),correct=int(good[i,j]),
                              p_without_record=float(base[i,j]),p_latest=float(latest[i,j]),
                              intensity=float(intensity[i,j]),share=float(sample_shares[j]),
                              next=int(new[i,j])) for j in selected]
            detail=dict(t=t,control=asdict(settings),before=int(before[i]),
                        **{key:value[i].item() for key,value in values.items()},
                        source=int(source[i]),signs=signs[i].tolist(),
                        source_times=[int(s-1) if s else None for s in dates[i]],
                        write_match=float(write_p[i]) if active[i] and r.write!="off" else None,
                        corrupt=bool(error[i]) if record[i]!=0 else None,
                        policies=policy_rows)
        return Frame(t,values,detail)

    def trace(self,steps:int,index:int=0):
        """JSON-compatible replay for one member of this batch."""
        integer(steps,"steps",0)
        integer(index,"index",0,self.worlds-1)
        if self.t:
            raise ValueError("for a full replay, call trace before any steps")
        return dict(schema="genesis.cohorts.1",seed=self.seed,arm=self.arm,
                    config=self.habitat.to_dict(),worlds=self.worlds,index=index,
                    initial_orientations=self.env[index].tolist(),
                    frames=[self.step(inspect=index).detail for _ in range(steps)])
