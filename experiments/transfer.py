"""H3b. Shared intervention starts and policies."""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

import numpy as np

from .common import read
from .transfer_pilot import mechanism,summary,OUT
from .checkpoint import transfer
from .provision_proof import a,b,cover,num

RAW = Path("runs/transfer")
TRACK = ("time","active","bare","writer","reader","complete","aligned","origins","one_offset",
         "largest","birth_simultaneous","birth_reader","birth_writer","cross","compatible",
         "positive","negative")
LOW = Fraction("0.13511571079")
HIGH = Fraction("0.13511571080")


@dataclass(frozen=True)
class Cohort:
    scenario: str
    K: int

    def name(self):
        return self.scenario+"_"+str(self.K)


def design():
    cfg = read("configs/transfer.json")
    cfg["laws"] = read("configs/transfer_pilot.json")
    if cfg["n"]%cfg["block"]:
        raise ArithmeticError("incomplete block")
    cohorts = [Cohort(n,K) for n in cfg["pilot_settings"] for K in cfg["K"]]
    for c in cohorts:
        m = mechanism(cfg["laws"],c.scenario)
        if (m.d,m.same,m.setting,m.reset,m.g)!=(8,.96,.15,.97,.99):
            raise ArithmeticError("need a new boundary")
        for f in cfg["multipliers"]:
            K = c.K*f
            if LOW*K//1!=HIGH*K//1 or (LOW*K).denominator==1:
                raise ArithmeticError("cannot resolve boundary at these counts")
    low,high = num(LOW),num(HIGH)
    if (low-cover(low*(a+b*low))).lo<=0 or (cover(high*(a+b*high))-high).lo<=0:
        raise ArithmeticError("uncertified bracket")
    return cfg,cohorts


def witness(record,K,f):
    p = summary(record,K)
    return bool(p["full"] and int(p["both_dominant"])<LOW*K*f and
                int(min(p["active"],p["old"]))>HIGH*K*f)


def gates(m,record,arms):
    """Catalog exact policy identities at the fixed two-layer checkpoint."""
    u,x,w = transfer(m,record)
    role = np.array(u.roles)
    use = (x>0)&(role[:,1]>=0)
    supply = ((x>0)|(w>0))&(role[:,0]>=0)
    relevant = use[:,None]&supply[None,:]
    group = {}
    rules = []
    representatives = []
    for pos,arm in enumerate(arms):
        if arm=="route":
            r = record[:,2] if len(record) else [-1]
            v = u.policy("group",r)
        elif arm=="reading":
            v = u.policy("group",role[:,1])
        else:
            v = u.policy(arm.split("_")[0])
        shuffle = arm.endswith("_shuffle")
        key = (v[relevant].tobytes(),shuffle)
        i = group.setdefault(key,pos)
        representatives.append(i)
        rules.append((v,shuffle))
    return u,x,w,rules,representatives


def records(cfg,c):
    """Reconstruct the ragged checkpoint rows and protected history observations."""
    with np.load(OUT/"checkpoints"/(c.name()+".npz"),allow_pickle=False) as f:
        q,s,t,owner = (f[j] for j in ("rows","offsets","track","representative"))
        if (tuple(f["fields"])!=TRACK or len(t)!=cfg["n"] or not np.array_equal(f["dates"],cfg["dates"])
            or len(s)!=len(t)+1 or s[-1]!=len(q) or s[0]!=0 or np.any(np.diff(s)<0)):
            raise ArithmeticError("invalid checkpoint archive")
        r = [q[i:j] for i,j in zip(s,s[1:])]
        return r,{k:t[:,:,i] for i,k in enumerate(TRACK)},owner
