"""Individual controller histories with reconstructible physical inputs and ancestry."""
from __future__ import annotations

from dataclasses import asdict, dataclass, replace
from copy import deepcopy
from pathlib import Path
import json

import numpy as np

from .conventions import Convention
from .finite import integer
from .randomness import stream


@dataclass(frozen=True, slots=True)
class SiteRule:
    rule: Convention
    capacity: int = 128
    initial: int | None = None
    opening: str = "random"
    mode: str = "normal"
    placement: str = "matching"
    shuffle: bool = False

    def __post_init__(self):
        if not isinstance(self.rule, Convention):
            raise ValueError("require a Convention")
        integer(self.capacity, "capacity", 1, 10**6)
        if self.initial is not None:
            integer(self.initial, "initial", 0, self.capacity)
        if self.opening not in ("random", "aligned", "zero", "balanced"):
            raise ValueError("unknown opening")
        if self.mode not in ("normal", "bypass", "random", "shift"):
            raise ValueError("unknown mode")
        if not isinstance(self.shuffle, bool):
            raise ValueError("shuffle must be a Boolean")
        if self.placement not in ("matching", "collision"):
            raise ValueError("unknown placement")

    @classmethod
    def load(cls, path):
        data = json.loads(Path(path).read_text(encoding="utf8"))
        rule = Convention(**data.pop("rule"))
        return cls(rule, **data)


@dataclass(slots=True)
class Sites:
    # Each column holds a site. w and r use -1 for vacancy, k uses d for blank.
    w: np.ndarray
    r: np.ndarray
    k: np.ndarray
    x: np.ndarray
    m: np.ndarray
    origin: np.ndarray
    parent: np.ndarray
    reserved: np.ndarray
    writer_origin: np.ndarray

    def census(self, d):
        on = self.w >= 0
        code = (d*self.w[on]+self.r[on])*(d+1)+self.k[on]
        shape = (d, d, d+1)
        return np.bincount(code, minlength=d*d*(d+1)).reshape(shape)


@dataclass(slots=True)
class Round:
    before: Sites
    after: Sites
    t: int
    regime: SiteRule
    read: np.ndarray
    working: np.ndarray
    reset: np.ndarray
    new_high: np.ndarray
    work: np.ndarray
    delivered: np.ndarray
    issued: np.ndarray
    sent: np.ndarray

    def summary(self):
        rule = self.regime.rule
        d = rule.d
        old, new = self.before, self.after
        K = len(old.w)
        active = old.w >= 0
        valid = active & (old.k != d)
        on = new.w >= 0
        lined = (old.r == old.k) & valid
        off = np.bincount(old.w[active], minlength=d)
        readers = np.bincount(old.r[active], minlength=d)
        previous = np.bincount(old.k[old.k != d], minlength=d)
        n, n0 = int(active.sum()), int(previous.sum())
        roots = np.bincount(old.origin[active], minlength=K)
        effective = np.where(valid, (old.k+1) % d if self.regime.mode == "shift"
                             else old.k, d)
        interpreted = int((valid & (old.r == effective)).sum())
        if self.regime.mode in ("bypass", "random"):
            interpreted = 0
        m = rule.high[old.r[active], effective[active]]
        if self.regime.mode == "random":
            m.fill(rule.base)
        mean = 0. if self.regime.mode == "bypass" else rule.reset*(m-rule.setting).sum()/K
        work = self.work.sum()
        same = valid & (old.parent == np.arange(K))
        incoming = valid & ~same
        distinct = valid & (old.writer_origin>=0) & (old.origin != old.writer_origin)
        ranks = np.bincount(old.r[lined & (old.w == old.r)], minlength=d)
        return dict(t=self.t, mode=self.regime.mode, local=rule.local, before=n, after=int(on.sum()),
                    shuffle=self.regime.shuffle, placement=self.regime.placement,
                    previous=n0, valid=int(valid.sum()), matched=int(lined.sum()),
                    compatible_after_filter=interpreted,
                    own=int(same.sum()), own_matches=int((same & lined).sum()),
                    other=int(incoming.sum()), other_matches=int((incoming & lined).sum()),
                    distinct=int(distinct.sum()), distinct_matches=int((distinct & lined).sum()),
                    public=float(readers @ previous/(n*n0)) if n*n0 else None,
                    agreement=int(ranks.max()), sign=int(ranks.argmax()) if ranks.max() else None,
                    writers=off.tolist(), readers=readers.tolist(), preceding=previous.tolist(),
                    origins=int((roots != 0).sum()),
                    root_concentration=float(np.dot(roots, roots)/n**2) if n else None,
                    work=int(work), expected_work_per_site=float(mean), effort=n+int(work),
                    delivered=int(self.delivered.sum()), held=int(new.reserved.sum()),
                    available=int(self.sent.sum()), wasted=int(self.delivered.sum()-on.sum()),
                    filled=int(on.sum()), capacity=K)

    def detail(self):
        def encode(s):
            return {attr: getattr(s, attr).tolist() for attr in s.__slots__}
        record = self.summary()
        record["old"] = encode(self.before)
        record["next"] = encode(self.after)
        for name in ("read", "working", "reset", "new_high", "work", "delivered", "issued", "sent"):
            record["site_"+name] = getattr(self, name).tolist()
        return record


class MarkHistory:
    """A one-world engine. Common random numbers couple forks by site and round."""
    def __init__(self, habitat: SiteRule, seed: int):
        self.habitat = habitat
        self.t, self.seed = 0, integer(seed, "seed", 0)
        K, d = habitat.capacity, habitat.rule.d
        active = K if habitat.initial is None else habitat.initial
        self.rng = {label: stream(seed, "marks", label)
                    for label in ("initial", "drive", "bath", "tickets", "routing",
                                  "mask", "change", "intervention", "shuffle")}
        rng = self.rng["initial"]
        w = rng.integers(0, d, size=K)
        r = rng.integers(0, d, size=K)
        if habitat.opening == "aligned":
            r = w.copy()
        elif habitat.opening == "zero":
            w.fill(0)
            r.fill(0)
        elif habitat.opening == "balanced":
            codes = rng.permutation(np.arange(active) % (d*d))
            w[:active], r[:active] = codes//d, codes % d
        roots = np.arange(K)
        if active < K:
            w[active:] = r[active:] = -1
            route = rng.permutation(K)
            w, r = w[route], r[route]
            roots[w < 0] = -1
        self.sites = Sites(w, r, np.full(K, d), rng.integers(0, d, size=K),
                           rng.integers(0, d, size=K), roots, np.full(K, -1), np.zeros(K, bool), np.full(K, -1))

    def fork(self, **changes):
        out = deepcopy(self)
        params = {k: changes.pop(k) for k in tuple(changes) if k in asdict(self.habitat.rule)}
        if {"d"} & params.keys() or not set(changes) <= {"mode", "placement", "shuffle"}:
            raise ValueError("cannot change the sites, founders or alphabet at a fork")
        out.habitat = replace(self.habitat, rule=replace(self.habitat.rule, **params), **changes)
        return out

    def step(self):
        habitat = self.habitat
        rule, K = habitat.rule, habitat.capacity
        old = self.sites
        d = rule.d
        active = old.w >= 0
        rng = self.rng
        # The full stream advances even while a site is unoccupied.
        jump = rng["drive"].integers(1, d, size=K)*(rng["drive"].random(K) >= rule.same)
        x = (old.x+jump) % d
        replace_mark = rng["intervention"].integers(0, d, size=K)
        read = old.m
        if habitat.mode == "random":
            read = replace_mark
        elif habitat.mode == "shift":
            read = (old.m+1) % d
        y = np.where(active, (x-read+old.r) % d, -1)
        new_mark = np.where(active, (x+old.w) % d, rng["mask"].integers(0, d, size=K))
        mark_type = np.where(active, old.w, d)
        reset = rng["bath"].random(K) < rule.reset
        chosen = rng["bath"].random(K) < rule.setting
        operating = active & (habitat.mode != "bypass")
        reset &= operating
        high = y == 0
        new_high = np.where(reset, chosen, high)
        work = high.astype(int)-new_high
        issued = active.astype(int)+work
        passes = rng["tickets"].random((2, K)) < rule.success
        delivered = ((np.arange(2)[:, None] < issued) & passes).sum(axis=0)
        reserved = (rng["tickets"].random(K) < rule.local) & (delivered > 0)
        sent = delivered-reserved
        parent = np.where(reserved, np.arange(K), -1)
        # Independent priorities for each possible ticket. The array shapes
        # remain unchanged across a fork even if counts or destinations differ.
        priorities = rng["routing"].random((2, K))
        rank = rng["routing"].random(K)
        target = rng["routing"].random((2, K))
        attempts = np.arange(2)[:, None] < sent
        sources = np.nonzero(attempts)[1]
        order = np.argsort(priorities[attempts], kind="stable")
        free = np.flatnonzero(~reserved)
        if habitat.placement == "matching":
            many = min(len(order), len(free))
            places = free[np.argsort(rank[free], kind="stable")[:many]]
            parent[places] = sources[order[:many]]
        elif len(free) and len(order):
            positions = free[(target[attempts][order]*len(free)).astype(int)]
            selected, pos = np.unique(positions, return_index=True)
            parent[selected] = sources[order[pos]]
        use = parent >= 0
        flip = rng["change"].random((2, K)) < rule.change
        delta = rng["change"].integers(1, d, size=(2, K))*flip
        w = np.where(use, (old.w[parent]+delta[0]) % d, -1)
        r = np.where(use, (old.r[parent]+delta[1]) % d, -1)
        roots = np.where(use, old.origin[parent], -1)
        # Permute complete winners after copying. Previous writers and marks
        # remain attached to sites. The reservation flag follows the winner.
        route = rng["shuffle"].permutation(K)
        if habitat.shuffle:
            source = route[use[route]]
            for field in (w, r, roots, parent, reserved):
                field[use] = field[source]
        self.sites = Sites(w, r, mark_type, x, new_mark, roots, parent, reserved, old.origin.copy())
        t = self.t
        self.t += 1
        return Round(old, self.sites, t, habitat, read, y, reset, new_high, work,
                     delivered, issued, sent)


def site_event(frame: Round, site: int) -> dict:
    """Two incoming channels and all children of this one use."""
    rule = frame.regime.rule
    i = integer(site, "site", 0, frame.regime.capacity-1)
    old, new = frame.before, frame.after
    active = old.w[i] >= 0
    valid = old.k[i] != rule.d
    def nonneg(v):
        return int(v) if v >= 0 else None
    children = []
    for j in np.flatnonzero(new.parent == i):
        children.append(dict(site=int(j), reserved=bool(new.reserved[j]), write=int(new.w[j]),
                             read=int(new.r[j]), origin=int(new.origin[j])))
    mask = frame.regime.mode
    if active:
        k = int(old.k[i])
        if mask == "random":
            k = rule.d
        if mask == "shift" and valid:
            k = (k+1)%rule.d
        high = float(rule.high[old.r[i], k])
        mean = 0. if mask == "bypass" else rule.reset*(high-rule.setting)
    else:
        high, mean = None, 0.
    return dict(index=i, active=bool(active), mark_valid=bool(valid),
                mark_source=int(old.k[i]) if valid else None,
                mark_origin=nonneg(old.writer_origin[i]), previous_symbol=int(old.x[i]),
                original_mark=int(old.m[i]), supplied_mark=int(frame.read[i]),
                input=int(new.x[i]), mode=mask, parent=nonneg(old.parent[i]),
                origin=nonneg(old.origin[i]), arrived_by_reservation=bool(old.reserved[i]),
                write=nonneg(old.w[i]), read=nonneg(old.r[i]), high_probability=high,
                working=nonneg(frame.working[i]), reset=bool(frame.reset[i]),
                returned_high=bool(frame.new_high[i]) if active else None, expected_work=mean,
                work=int(frame.work[i]), attempts=int(frame.issued[i]),
                delivered=int(frame.delivered[i]), pooled=int(frame.sent[i]),
                unseated=int(frame.delivered[i])-len(children), children=children,
                left_mark=int(new.m[i]), arriving_source=nonneg(new.parent[i]))


def record(habitat: SiteRule, seed: int, steps: int, *, site=None, detail=False,
           fork=None, duration=None, changes=None):
    """Run a history with optional intervention on a shared prefix [0,fork)."""
    integer(steps, "steps", 1, 10**6)
    if site is not None:
        integer(site, "site", 0, habitat.capacity-1)
    if fork is not None:
        integer(fork, "fork", 0, steps-1)
        duration = steps-fork if duration is None else integer(duration, "duration", 1, steps-fork)
        if not changes:
            raise ValueError("a fork requires a change")
    elif duration is not None or changes:
        raise ValueError("interventions require a fork time")
    if detail and habitat.capacity*(steps+(steps-fork if fork is not None else 0)) > 2_000_000:
        raise ValueError("full ledger too large, select a site or reduce the run length")
    engine = MarkHistory(habitat, seed)
    log = dict(schema="genesis.marks.1", config=asdict(habitat), seed=seed, steps=steps,
               site=site, detail=bool(detail), baseline=[], intervention=None)
    other = None
    def measure(frame):
        row = frame.detail() if detail else frame.summary()
        if site is not None:
            row["site"] = site_event(frame, site)
        return row
    for t in range(steps):
        if t == fork:
            other = engine.fork(**changes)
            log["intervention"] = dict(start=t, duration=duration, changes=changes,
                                       config=asdict(other.habitat), continuation=[])
        if other is not None:
            if t == fork+duration:
                other.habitat = habitat
            log["intervention"]["continuation"].append(measure(other.step()))
        log["baseline"].append(measure(engine.step()))
    return log
