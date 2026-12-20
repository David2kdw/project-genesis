"""F4. Generate paired prefixes and continuation data for three intervention panels."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path
from time import monotonic

import numpy as np

from genesis.conventions import Convention
from genesis.marks import MarkHistory, SiteRule
from genesis.randomness import stream
from .common import read
from .convention_counts import continuation, compile_kernel

OUT = Path("results/handoff")
CONFIG = "configs/forks.json"


def origins(s):
    """Pre-encounter counts. Same-site compares parent position with mark position."""
    K = len(s.w)
    on = s.w >= 0
    n = int(on.sum())
    valid = on & (s.k < 2)
    own = valid & (s.parent == np.arange(K))
    new = valid & (s.origin != s.writer_origin)
    ok = s.r == s.k
    sizes = np.bincount(s.origin[on], minlength=K)
    if (np.any(new & own) or np.any(s.writer_origin[valid] < 0) or
            np.any(on & (s.origin < 0))):
        raise ArithmeticError("invalid ancestry")
    row = dict(n=n, roots=np.count_nonzero(sizes), sumsq=int(sizes @ sizes),
               blank=n-int(valid.sum()), top=max(np.count_nonzero(on & ok & (s.w==a) & (s.r==a))
                                              for a in (0,1)))
    for name, mask in [("own",own), ("other",valid & ~own), ("distinct",new)]:
        row[name] = np.count_nonzero(mask)
        row[name+"_aligned"] = np.count_nonzero(mask & ok)
    return row


def advance(model, steps):
    for _ in range(steps):
        if not np.any(model.sites.w>=0):
            break
        model.step()


def physical(job):
    cfg, K, i = job
    data = cfg["B"]
    seed = int(stream(cfg["seed"], "forks", "B", str(K), str(i)).integers(2**62))
    model = MarkHistory(SiteRule(Convention(**cfg["rule"]), K), seed)
    prefix = []
    for t in data["prefix"]:
        advance(model, t-model.t)
        prefix.append(origins(model.sites))
    if data["prefix"][-1] != data["fork"]:
        raise ValueError("final snapshot must be at fork")
    def pack(rows):
        return np.array([list(row.values()) for row in rows], dtype=np.int32)
    out = {"prefix":pack(prefix)}
    for arm in data["arms"]:
        other = model.fork(**cfg["A"]["arms"][arm])
        rows = []
        for t in data["times"]:
            advance(other, t+data["fork"]-other.t)
            rows.append(origins(other.sites))
        out[arm] = pack(rows)
    return list(prefix[0]), out


def run_b(cfg, pool):
    for K, n in cfg["B"]["sizes"]:
        draws = list(pool.map(physical, ((cfg, K, i) for i in range(n))))
        schema = draws[0][0]
        if any(x != schema for x, _ in draws):
            raise ArithmeticError("inconsistent columns")
        arrays = {arm:np.stack([sample[arm] for _,sample in draws])
                  for arm in draws[0][1]}
        yield K, dict(schema=np.array(schema), **arrays)


def stream_f(cfg, panel, K, *parts):
    return stream(cfg["seed"], "forks", panel, str(K), *map(str, parts))


def branch(job):
    cfg, panel, K, origin, t, key, changes = job
    mods = changes.copy()
    settings = {}
    for k in ("local", "change"):
        if k in mods:
            settings[k] = mods.pop(k)
    rule = replace(Convention(**cfg["rule"]), **settings)
    rng = stream_f(cfg, panel, K, "future", t, key)
    y = continuation(rng, rule, K, origin, cfg[panel]["times"], **mods)
    if np.any(y[:,0] != origin) or np.min(y)<0 or y.sum(axis=(2,3,4)).max()>K:
        raise ArithmeticError("prefix mismatch")
    return f"at{t}_{key}", y.astype(np.uint16)


def offerings(cfg):
    return {mode+str(round(local*100)):dict(local=local, placement=mode)
            for local in cfg["C"]["locals"] for mode in ("collision", "matching")}


def run_counts(cfg, panel, pool):
    data = cfg[panel]
    for K, n in data["sizes"]:
        if K>65535:
            raise ValueError("counts exceed this archive format")
        rule = Convention(**cfg["rule"])
        rng = stream_f(cfg, panel, K, "start")
        init = np.zeros((n, 2, 2, 3), dtype=np.int64)
        init[:,:,:,2] = rng.multinomial(K, [.25]*4, size=n).reshape(n,2,2)
        shared = continuation(rng, rule, K, init, data["forks"])
        arms = data["arms"] if panel=="A" else offerings(cfg)
        jobs = [(cfg, panel, K, shared[:,j], t, arm, changes)
                for j,t in enumerate(data["forks"]) for arm,changes in arms.items()]
        yield K, dict(pool.map(branch, jobs))


def run(panels, workers):
    cfg = read(CONFIG)
    OUT.mkdir(parents=True, exist_ok=True)
    start = monotonic()
    if "A" in panels or "C" in panels:
        compile_kernel()
    with ProcessPoolExecutor(workers) as pool:
        for panel in panels:
            batches = run_b(cfg, pool) if panel=="B" else run_counts(cfg, panel, pool)
            for K, data in batches:
                np.savez_compressed(OUT/f"{panel}{K}.npz", **data)
                print(panel, K, round(monotonic()-start,1), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--panels", choices=("A","B","C"), nargs="+", default=("A","C","B"))
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    run(args.panels, args.workers)
