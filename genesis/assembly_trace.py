"""A site-by-site G1/G2 implementation for inspection, separate from the count engine."""
from __future__ import annotations

from dataclasses import asdict

import numpy as np

from .assembly import Scheme
from .finite import integer
from .randomness import stream


def placement(rng, viable, local, collision):
    """Give one claim priority, then place each spare without using origin tags."""
    k = len(viable)
    home = (viable>0) & (rng.random(k)<local)
    parent = np.full(k,-1,dtype=np.int64)
    parent[home] = np.flatnonzero(home)
    free = np.flatnonzero(~home)
    spares = np.repeat(np.arange(k),viable-home)
    rng.shuffle(spares)
    if len(free) and len(spares):
        if collision:
            # The first in a random order is uniform within each destination.
            targets = rng.choice(free,size=len(spares))
            places,first = np.unique(targets,return_index=True)
            parent[places] = spares[first]
        else:
            rng.shuffle(free)
            use = min(len(free),len(spares))
            parent[free[:use]] = spares[:use]
    return home,parent


def copy(rng, rule, w, r, sources, prob):
    """Independent circuit changes in child order. A negative offset means absent."""
    n = len(sources)
    wp,rp = w[sources],r[sources]
    bare = (wp<0)&(rp<0)
    pw,pr,j,u,v,loss = prob
    add = rng.choice(4,n,p=[1.-pw-pr-j,pw,pr,j])
    have_w = np.where(bare,(add==1)|(add==3),rng.random(n)<np.where(wp<0,u,1.-loss))
    have_r = np.where(bare,(add==2)|(add==3),rng.random(n)<np.where(rp<0,v,1.-loss))
    child_w = np.where(have_w,np.where(wp>=0,wp,rng.integers(rule.d,size=n)),-1)
    child_r = np.where(have_r,np.where(rp>=0,rp,rng.choice(rule.d,n,p=rule.theta)),-1)
    return child_w,child_r


def history(rule: Scheme, capacity, seed, rounds, *, placement_rule="matching",
            target=None, site=None, events=False, detail=False, initial=None,
            freeze_at=None):
    """Start full and bare unless an explicit K-by-2 offset table is supplied.

    If freeze_at is supplied all new acquisitions cease at and after the
    first census with that many complete controllers. Loss continues.
    Census t precedes the operation at t. Observations include reads on the
    target census. Ticket output of that last round is not used for stopping.
    """
    k = integer(capacity,"capacity",1)
    rounds = integer(rounds,"rounds",0)
    if placement_rule not in ("matching","collision"):
        raise ValueError("unknown placement")
    if target is not None:
        target = integer(target,"target",1,k)
    if site is not None:
        site = integer(site,"site",0,k-1)
    if freeze_at is not None:
        freeze_at = integer(freeze_at,"acquisition cutoff",1,k)
    trigger = None
    p = rule.trials(k)
    rng = stream(seed,"assembly sites")
    w = np.full(k,-1,dtype=np.int64)
    r = w.copy()
    if initial is not None:
        offsets = np.asarray(initial)
        if (offsets.shape!=(k,2) or offsets.dtype.kind not in "iu" or
                np.any(offsets< -1) or np.any(offsets>=rule.d)):
            raise ValueError("invalid initial circuit offsets")
        w,r = offsets.astype(np.int64).T.copy()
    live = np.ones(k,dtype=bool)
    previous = rng.integers(rule.d,size=k)
    old_w = np.full(k,-1,dtype=np.int64)
    old_tag = np.zeros(k,dtype=np.int64)
    tags = np.zeros(k,dtype=np.int64)
    births = []
    for i0 in np.flatnonzero((w>=0)&(r>=0)):
        births.append(dict(id=len(births)+1,time=0,site=int(i0),route="initial",
                           writer=int(w[i0]),reader=int(r[i0]),reserved=False,mark=-1))
        tags[i0] = len(births)
    rows,consumed = [],[]
    cumulative = np.zeros(4,dtype=np.int64)
    for t in range(rounds+1):
        # The actual stream, offset transformation and thermal contact.
        delta = np.where(rng.random(k)<rule.same,0,rng.integers(1,rule.d,size=k))
        now = (previous+delta)%rule.d
        valid = old_w>=0
        raw = np.where(valid,(previous+old_w)%rule.d,rng.integers(rule.d,size=k))
        uses = r>=0
        high = uses&((now-raw+r)%rule.d==0)
        shadow = uses&((now-rng.integers(rule.d,size=k)+r)%rule.d==0)
        bath = rng.random(k)<rule.setting
        relax = uses&(rng.random(k)<rule.reset)
        work = relax*(high.astype(int)-bath)
        alternative = relax*(shadow.astype(int)-bath)
        paired = tags>0
        crossing = paired & (old_tag>0) & (tags!=old_tag)
        reads = np.flatnonzero(crossing)
        gain = (work-alternative)*crossing
        changes = np.array([len(reads),np.sum(crossing&(old_w==r)),
                            np.sum(gain>0),np.sum(gain<0)])
        cumulative += changes
        count,compatible,helped,hurt = map(int,cumulative)
        if events:
            for i in reads:
                consumed.append(dict(time=t,site=int(i),sender=int(old_tag[i]),
                                     receiver=int(tags[i]),match=bool(r[i]==old_w[i]),
                                     work=int(work[i]),blank_work=int(alternative[i])))
        attempts = live.astype(int)+work
        viable = rng.binomial(attempts,np.where(w>=0,rule.g,rule.success))
        home,parent = placement(rng,viable,rule.local,placement_rule=="collision")
        n = int(live.sum())
        complete = int(paired.sum())
        if trigger is None and freeze_at is not None and complete>=freeze_at:
            trigger = t
            p[:5] = 0.
        labels,counts = np.unique(tags[paired],return_counts=True)
        positive = (r==w)&paired
        one = bool(complete and positive.sum()==complete and np.unique(w[paired]).size==1)
        rec = dict(time=t,active=n,bare=int((live&(w<0)&~uses).sum()),
                   writer=int(((w>=0)&~uses).sum()),reader=int(((w<0)&uses).sum()),
                   complete=complete,aligned=int(positive.sum()),origins=len(labels),
                   one_offset=one,largest=int(counts.max(initial=0)),
                   contacts=int(changes[0]),compatible=int(changes[1]),net=int(gain.sum()),
                   total_cross=count,total_compatible=compatible,positive=helped,negative=hurt,
                   work=int(work.sum()),attempts=int(attempts.sum()),viable=int(viable.sum()),
                   held=int(home.sum()),placed=int((parent>=0).sum()),births=len(births))
        rec["acquisition_open"] = trigger is None
        if site is not None or detail:
            columns = dict(active=live,writer=w,reader=r,origin=tags,input=now,mark=raw,
                           mark_offset=old_w,mark_origin=old_tag,public=crossing,high=high,
                           contact=relax,bath_high=bath,work=work,blank_work=alternative,
                           attempts=attempts,viable=viable,reserved=home,successor_source=parent)
            if site is not None:
                rec["site"] = {name:arr[site].item() for name,arr in columns.items()}
            if detail:
                rec["detail"] = {name:arr.tolist() for name,arr in columns.items()}
        rows.append(rec)
        if not n or t==rounds or (target and complete>=target):
            reason = "empty" if not n else "target" if target and complete>=target else "deadline"
            break

        dest = np.flatnonzero(parent>=0)
        source = parent[dest]
        new_w,new_r = copy(rng,rule,w,r,source,p)
        both = (new_w>=0)&(new_r>=0)
        new_tags = np.where(both,tags[source],0)
        old_w,old_tag = w.copy(),tags.copy()
        for f in np.flatnonzero(both&(new_tags==0)):
            i,j = dest[f],source[f]
            route = "writer" if w[j]>=0 else "reader" if r[j]>=0 else "simultaneous"
            if route=="writer" and home[i] and rng.random()>=rule.keep:
                old_w[i] = -1
            births.append(dict(id=len(births)+1,time=t+1,site=int(i),route=route,
                               writer=int(new_w[f]),reader=int(new_r[f]),
                               reserved=bool(home[i]),mark=int(old_w[i])))
            new_tags[f] = len(births)
        live = parent>=0
        w.fill(-1)
        r.fill(-1)
        tags.fill(0)
        w[dest],r[dest],tags[dest] = new_w,new_r,new_tags
        previous = now
    return dict(rule=asdict(rule),capacity=k,placement=placement_rule,seed=int(seed),
                rounds=rounds,site=site,target=target,stop=reason,census=rows,origins=births,
                freeze_at=freeze_at,freeze_round=trigger,
                public_reads=consumed if events else None)
