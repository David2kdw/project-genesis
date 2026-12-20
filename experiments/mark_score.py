"""F4. Paired changes, including failed prefixes. Keep the two origins of a mark distinct."""
from __future__ import annotations

from math import log, sqrt

import numpy as np

from .common import read, table
from .mark_forks import CONFIG, OUT, offerings


def stats(prefix, arrays, idx=None):
    row = prefix.copy()
    first = np.asarray(next(iter(arrays.values())))
    use = np.full(len(first), True) if idx is None else idx
    n = int(use.sum())
    row["n"] = n
    for key, x in arrays.items():
        v = np.asarray(x)[use]
        row[key] = v.mean() if n else ""
        row["se_"+key] = v.std(ddof=1)/sqrt(n) if n>1 else ""
    return row


def ratio(x, y):
    return x/y if y else ""


def score_counts(cfg, panel):
    data = cfg[panel]
    all_rows, paired = [], []
    arms = data["arms"] if panel=="A" else offerings(cfg)
    for K,n in data["sizes"]:
        with np.load(OUT/f"{panel}{K}.npz", allow_pickle=False) as archive:
            for fork in data["forks"]:
                def get(arm):
                    return archive[f"at{fork}_{arm}"].astype(np.int64).reshape(n,len(data["times"]),12)
                anchor = get(next(iter(arms)))[:,0]
                leader = np.sign(anchor[:,0]-anchor[:,10])
                hit = ((anchor.sum(1)==K) & (10*np.maximum(anchor[:,0],anchor[:,10])>=9*K))
                groups = {"all":np.ones(n, dtype=bool)}
                if panel=="A" and hit.sum()>=40:
                    groups["established"] = hit
                for name,changes in arms.items():
                    x = get(name)
                    if not np.array_equal(anchor, x[:,0]):
                        raise ValueError("not a common prefix")
                    ref = "keep" if panel=="A" else name.replace("collision","matching")
                    reference = get(ref)
                    unit = dict(K=K, fork=fork, arm=name, local=changes.get("local",cfg["rule"]["local"]))
                    for j,t in enumerate(data["times"]):
                        y = x[:,j]
                        m = y.sum(1)
                        den = np.maximum(1,m)
                        density = m/K
                        bias = (2*y[:,:6].sum(1)-m)/den
                        coherent = np.maximum(y[:,0], y[:,10])
                        current = np.sign(y[:,0]-y[:,10])
                        valid = m-y[:,2::3].sum(1)
                        matched = y[:,[0,4,6,10]].sum(1)
                        measures = dict(density=density, live=m>0, full=m==K,
                                        aligned=coherent/K, writer=bias, abs_writer=abs(bias),
                                        valid=valid/K, matched=matched/K)
                        for group, idx in groups.items():
                            base = dict(**unit,t=t,group=group)
                            row = stats(base,measures,idx)
                            use = idx & (current!=0) & (leader!=0)
                            alive = idx & (m>0)
                            same = int(((current==leader)&use).sum())
                            a = (coherent/den)[alive]
                            row.update(with_sign=int(use.sum()), same=same,
                                       same_rate=ratio(same,int(use.sum())),
                                       nonempty=int(alive.sum()),
                                       alive_alignment=a.mean() if len(a) else "",
                                       alive_match=ratio(matched[idx].sum(), valid[idx].sum()),
                                       q10=np.quantile(density[idx], .1), median=np.median(density[idx]),
                                       q90=np.quantile(density[idx], .9))
                            all_rows.append(row)
                            main = (panel=="A" and t in (120,1200)) or (panel=="C" and t==600)
                            if main and name!=ref:
                                comp = reference[:,j].sum(1)/K
                                delta = density-comp
                                left = dict(**base, ref=ref)
                                summary = stats(left, dict(delta=delta, base=comp, after=density,
                                                           less=delta<0, more=delta>0), idx)
                                paired.append(summary)
    return all_rows, paired


def score_sites(cfg):
    """Separate unconditional mass and conditional origin-specific performance."""
    data = cfg["B"]
    rule = cfg["rule"]
    rows = []
    for K,n in data["sizes"]:
        with np.load(OUT/f"B{K}.npz", allow_pickle=False) as rep:
            for name in ["prefix",*data["arms"]]:
                times = data["prefix"] if name=="prefix" else data["times"]
                for j,t in enumerate(times):
                    x = {k:values for k,values in zip(rep["schema"], rep[name][:,j,:].T)}
                    live = x["n"]>0
                    d = np.maximum(1,x["n"])
                    hhi = x["sumsq"]/d**2
                    if np.any(x["own"]+x["other"]+x["blank"] != x["n"]) or np.any(
                        x["distinct"] > x["other"]) or np.any(hhi>1):
                        raise ValueError("inconsistent panel B")
                    unit = dict(K=K,arm=name,step=t if name=="prefix" else data["fork"]+t)
                    for group,idx in [("all",np.ones(n, bool)), ("live",live)]:
                        measurements = dict(density=x["n"]/K, live=live, aligned=x["top"]/K,
                                            founders=x["roots"], one_founder=x["roots"]==1,
                                            concentration=hhi, blank=x["blank"]/K)
                        rates = {}
                        for k in ("own","other","distinct"):
                            v, z = x[k], x[k+"_aligned"]
                            measurements[k] = v/K
                            measurements[k+"_ok"] = z/K
                            # Work in units of one activation under normal reading.
                            mass_work = rule["reset"]*((rule["same"]-rule["setting"])*z+
                                        (1-rule["same"]-rule["setting"])*(v-z))
                            measurements[k+"_work"] = mass_work/K
                            rates[k+"_reads"] = int(v[idx].sum())
                            rates[k+"_fraction"] = ratio(z[idx].sum(),v[idx].sum())
                            rates[k+"_yield"] = ratio(mass_work[idx].sum(),v[idx].sum())
                        row = stats(dict(**unit,group=group),measurements,idx)
                        row.update(rates)
                        rows.append(row)
    return rows


def run(panels):
    cfg = read(CONFIG)
    multiplicity = (2*2*len(cfg["A"]["forks"])*len(cfg["A"]["sizes"])*(len(cfg["A"]["arms"])-1)
                    +len(cfg["C"]["locals"])*len(cfg["C"]["forks"])*len(cfg["C"]["sizes"]))
    for panel in panels:
        if panel=="B":
            table(OUT/"origins.csv",score_sites(cfg))
            continue
        result, changes = score_counts(cfg,panel)
        table(OUT/f"{panel}-profiles.csv",result)
        for rec in changes:
            # Paired density differences are in [-1,1]. Conditional groups only
            # use information collected at the fork, prior to any change.
            radius = sqrt(2*log(2*multiplicity/.05)/rec["n"])
            rec.update(comparisons=multiplicity,radius=radius,
                       lo=max(-1,rec["delta"]-radius),hi=min(1,rec["delta"]+radius))
        table(OUT/f"{panel}-effects.csv",changes)


if __name__ == "__main__":
    run("ACB")
