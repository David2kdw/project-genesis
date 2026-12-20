"""Inspect a previously simulated spatial history without rerunning it."""
from __future__ import annotations

from dataclasses import asdict

from .arrival import Forward
from .geometry import Navigation
from .space import History


def lineage(h: History,index):
    """List accepted activations from the initiating episode to this episode."""
    chain = []
    while index!=-1:
        if not 0<=index<len(h.episodes):
            raise ValueError("no such episode")
        e = h.episodes[index]
        if e.parent>=index:
            raise ValueError("circular ancestry")
        chain.append(dict(episode=index,**asdict(e)))
        index = e.parent
    return list(reversed(chain))


def attempt(h: History,index):
    if not 0<=index<len(h.attempts):
        raise ValueError("no such attempt")
    a = h.attempts[index]
    answer = dict(schema="genesis.attempt.1",attempt=index,**asdict(a),ancestry=lineage(h,a.parent))
    if a.kind=="relay":
        d = h.dynamics
        e = h.episodes[a.parent]
        targets,flight = Navigation(h.sites,d.speed,d.reach,d.neighbors).routes(e.site,a.depart)
        answer.update(source=e.site,age_at_departure=a.depart-e.start,choices=[
            dict(target=int(j),at=float(a.depart+t),flight=float(t),
                 distance=float(d.speed*t),probability=1./len(targets),chosen=bool(j==a.target))
            for j,t in zip(targets,flight)])
    if a.blocked_by!=-1:
        blocker = h.episodes[a.blocked_by]
        answer.update(blocker=asdict(blocker),eligible_after=blocker.stop+h.dynamics.refractory)
    if a.child!=-1:
        answer.update(activation=asdict(h.episodes[a.child]))
    return answer


def observe(h: History,time,observer,limit=None,delay=True,site=None):
    frame = Forward(h,observer,delay=delay).snapshot(time,limit)
    answer = dict(schema="genesis.observation.1",observer=observer,limit=limit,
                  delay=delay,snapshot=frame.values,partition=frame.partition(h))
    if site is not None:
        if not 0<=site<len(h.sites):
            raise ValueError("no such site")
        tau = float(h.sites.lookback(site,observer,time)) if delay else 0.
        signals = frame.signals.get(site,-1)
        traces = frame.relics.get(site,-1)
        current = frame.active.get(site,-1)
        visible = frame.visible.get(site,-1)
        if visible==-1:
            status = "no_evidence"
        elif current==-1:
            status = "vacant"
        elif visible==current:
            status = "same_episode"
        elif h.episodes[visible].root==h.episodes[current].root:
            status = "same_family_successor"
        else:
            status = "different_family_successor"
        answer.update(site=site,position_now=h.sites.at(site,time).tolist(),
                      source_time=time-tau,source_position=h.sites.at(site,time-tau).tolist(),
                      current=current,received_from=signals,trace_from=traces,
                      interpretation=status,active_ancestry=lineage(h,current),
                      evidence_ancestry=lineage(h,visible),
                      local_attempts=[i for i,a in enumerate(h.attempts)
                                      if a.target==site and a.arrival is not None and a.arrival<=time])
    return answer
