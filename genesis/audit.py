"""Independent chronological validation of a space ledger."""
from __future__ import annotations

from collections import defaultdict

import numpy as np

from .geometry import Sites
from .profiles import Profile, contains
from .space import Attempt, Dynamics, Episode, History


def restore(data: dict) -> History:
    if data["schema"]!="genesis.space.1":
        raise ValueError("expected a genesis.space.1 ledger")
    sites = Sites(data["position"],data["velocity"])
    d = Dynamics.from_dict(data["config"]["dynamics"])
    return History(sites,d,tuple(Profile.from_dict(p) for p in data["profiles"]),data["seed"],
                   [Episode(**item) for item in data["episodes"]],
                   [Attempt(**item) for item in data["attempts"]])


def _require(test, reason):
    if not test:
        raise ValueError(reason)


def audit(history: History):
    """Replay acceptance and kinematics, without simulation or random draws.

    Does not test omitted attempts, probabilities, random seeds, or the ranking
    of possible alternatives for each launch. The spatial index is separately
    checked against a full pair calculation by the geometry tests.
    """
    h = history
    d = h.dynamics
    episodes = h.episodes
    events = []
    trace = []
    flights = 0
    largest = 0.
    for i,a in enumerate(h.attempts):
        _require(0<=a.depart<=d.horizon,f"departure out of bounds {i}")
        if a.kind=="relay":
            _require(0<=a.parent<len(episodes),f"missing sender {i}")
            e = episodes[a.parent]
            p = h.profiles[e.profile]
            _require(contains(p.launch,a.depart-e.start),f"not launch-enabled {i}")
            if a.arrival is None:
                _require(a.target==-1 and a.outcome=="unreachable" and a.child==a.blocked_by==-1,
                         f"invalid unreachable proposal {i}")
                continue
            _require(a.arrival>a.depart and 0<=a.target<len(h.sites) and a.target!=e.site,
                     f"invalid destination or travel time {i}")
            a0 = h.sites.at(e.site,a.depart)
            b1 = h.sites.at(a.target,a.arrival)
            length = float(np.linalg.norm(b1-a0))
            residual = abs(length-d.speed*(a.arrival-a.depart))
            largest = max(largest,residual)
            tol = 1e-9*(1+length)+1e-14*(a.arrival+np.linalg.norm(a0))
            _require(residual<=tol and length<=d.reach+tol,f"impossible flight {i}")
            flights += 1
        else:
            _require(a.kind in ("origin","anchor") and a.parent==-1 and
                     a.depart==a.arrival and 0<=a.target<len(h.sites),f"invalid source {i}")
            if a.kind=="anchor":
                trace.append((a.depart,a.target))
        if a.arrival>d.horizon:
            _require(a.outcome=="flight" and a.blocked_by==a.child==-1,f"bad censoring {i}")
            continue
        events.append((a.arrival,("anchor","origin","relay").index(a.kind),i))
    _require(tuple(trace)==d.anchors,"wrong anchors")
    endings = {}
    visits = defaultdict(int)
    accepted = 0
    for s,_,i in sorted(events):
        a = h.attempts[i]
        j = a.target
        if j in endings:
            blocked,stop = endings[j]
            if s<stop+d.refractory:
                outcome = "busy" if s<stop else "refractory"
                _require(a.outcome==outcome and a.blocked_by==blocked and a.child==-1,
                         f"wrong refusal {i}")
                continue
        _require(a.outcome=="accepted" and a.child==accepted and a.blocked_by==-1
                 and accepted<len(episodes),f"wrong allocation {i}")
        e = episodes[accepted]
        _require(0<=e.profile<len(h.profiles),f"missing profile {accepted}")
        _require(e.start==s and e.stop==s+h.profiles[e.profile].duration and e.site==j and
                 e.ordinal==visits[j] and e.parent==a.parent and e.via==i,
                 f"wrong episode {accepted}")
        if a.parent<0:
            _require(e.root==accepted and e.depth==0,f"wrong root {accepted}")
        else:
            parent = episodes[a.parent]
            _require(e.parent<accepted and e.root==parent.root and e.depth==parent.depth+1,
                     f"wrong ancestry {accepted}")
        endings[j] = accepted,e.stop
        visits[j] += 1
        accepted += 1
    _require(accepted==len(episodes),"unexplained episodes")
    return dict(episodes=accepted,flights=flights,max_distance_error=largest)


def audit_file(data):
    h = restore(data)
    summary = audit(h)
    _require(data["totals"]==h.totals(),"totals disagree")
    cfg = data["config"]
    snaps = [h.snapshot(t,cfg.get("observer",[0.,0.,0.]),cfg.get("limit"))
             for t in cfg.get("times",[h.dynamics.horizon])]
    _require(data["snapshots"]==snaps,"snapshots disagree")
    return dict(schema="genesis.audit.1",**summary,checked_snapshots=len(snaps))
