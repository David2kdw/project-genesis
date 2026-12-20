"""Score the frozen G panel, including failures, time limits and an adverse service."""
from __future__ import annotations

from collections import defaultdict
import csv
from math import exp, hypot, log, sqrt

import numpy as np

from .assembly import as_dict
from .assembly_panel import design, OUT, LABELS, WEIGHT
from .assembly_sample import load
from .common import table


def rows(key):
    with (OUT/(key+".csv")).open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f))


def measurement(c,setting,metric,y,target=None,divisor=None):
    """History is always the independent unit, even for ratios of totals."""
    mean = se = diff = z = miss = None
    if divisor is None:
        total = len(y)
        if total:
            mean = y.mean()
            if total>1:
                se = y.std(ddof=1)/sqrt(total)
    else:
        total = divisor.sum()
        if total:
            mean = y.sum()/total
            se = (y-mean*divisor).std(ddof=1)/(sqrt(c.n)*divisor.mean())
    if mean is not None and target is not None:
        diff = mean-target
        if se is not None:
            miss = int(abs(diff)>1.96*se)
            if se>0:
                z = diff/se
    return dict(**c.fields(),setting=setting,metric=metric,denominator=total,
                observed=mean,se=se,target=target,difference=diff,z=z,flag=miss)


def score(c,data,pred):
    sample = []
    stops = []
    q = as_dict(data)
    end = q["time"][:,-1]
    alive = q["active"][:,-1]>0
    for slot,setting in enumerate(LABELS[:-1]):
        date = setting=="date"
        view = data[:,slot,:].copy()
        ok = view[:,0]>=0
        remaining = (~ok)&alive
        if date:
            if remaining.any():
                raise ArithmeticError("missing calendar follow-up")
            view[~ok] = data[~ok,-1]
            ok = np.ones(c.n,dtype=bool)
        else:
            if np.any(remaining&(end<c.cap)):
                raise ArithmeticError("unknown outcome before cap")
            stops.append(dict(**c.fields(),setting=setting,threshold=c.thresholds[slot],
                              hits=int(ok.sum()),extinct_misses=int((~ok&~alive).sum()),
                              censored=int(remaining.sum()),lower=ok.mean(),
                              upper=ok.mean()+remaining.mean(),end_mean=end.mean()))
        counts = as_dict(view)
        J = counts["complete"]
        norm = np.maximum(J,1.)
        sq,fourth = counts["all_square"],counts["all_fourth"]
        pairs = np.maximum(J*J-sq,0.)
        eligible = counts["compatible_mass"]
        C,good = counts["cross"],counts["compatible"]
        plus,minus = counts["positive"],counts["negative"]
        work = plus-minus
        reuse = work**2-(plus+minus)
        growing = c.growing
        at_root = growing and setting in ("root","large")
        covered = date and growing
        uniform = c.rule.reader_law is None

        def add(name,y,guess=None,divisor=None):
            target = float(pred[guess]) if isinstance(guess,str) else guess
            sample.append(measurement(c,setting,name,np.asarray(y,dtype=float),target,divisor))

        if not date:
            add("hit",ok,"establish")
            add("one_origin",counts["origins"][ok]==1,"one_origin" if growing else None)
            add("one_offset",counts["one_offset"][ok],"one_offset" if growing else None)
            add("round",counts["time"][ok])
            add("overshoot",J[ok]/c.thresholds[slot])
            add("origins",counts["origins"],"rate" if growing else None)
            add("largest",counts["largest"]/norm)
            add("matched_fraction",counts["aligned"]/norm,"establish" if growing else None)
            add("one_pair",sq/norm**2,"one_pair" if growing else None)
            add("distinct",pairs/norm**2,"distinct" if growing else None)
            add("repeated",np.maximum(0.,sq**2-fourth)/norm**4,"repeated" if growing else None)
            for key in ("simultaneous","reader","writer"):
                name = "share_"+key
                add(name,counts["mass_"+key]/norm,name if growing else None)
                add("origin_"+key,counts["n_"+key],
                    ("simultaneous" if key=="simultaneous" else key+"_first") if growing else None)
        else:
            tilt = np.exp(-WEIGHT*J/c.H)
            add("tilt",tilt,"tilt" if covered else None)
            add("tilt_pairs",tilt*pairs/c.K,"tilt_pairs" if covered else None)
            add("tilt_compatible",tilt*eligible/c.K,"tilt_compatible" if covered else None)
            add("scaled_count",J/c.H,float(pred["scale"])*float(pred["amplitude"]) if covered else None)
        for key,v in (("cross",C),("compatible",good),("work",work),("reuse",reuse)):
            add(key,v,"fixed_"+key if covered and (key!="reuse" or uniform) else None)
        add("any",C>0,0. if growing and setting=="early" else None)
        add("any_compatible",good>0,0. if growing and setting=="early" else None)
        add("help",plus)
        add("harm",minus)
        add("compatible_per_read",good,"match" if (at_root or covered) else None,C)
        add("work_per_read",work,"gain" if (at_root or covered) else None,C)
        if at_root or covered:
            factor = float(pred["cc"])/c.K
            add("zero_gap",(C==0).astype(float)-np.exp(-factor*pairs),0.)
            add("compatible_zero_gap",(good==0).astype(float)-np.exp(-factor*eligible),0.)
            if at_root:
                scale = np.where(ok,factor*J**2,1.)
                for name,v in (("cross",C),("compatible",good),("work",work),("reuse",reuse)):
                    add("normalized_"+name,v/(scale**(2 if name=="reuse" else 1)),
                        "root_"+name if name!="reuse" or uniform else None)
    return sample,stops


def clock(c,data,p,curve,count):
    t = data[:,1,0]
    if len(curve)>c.cap+1:
        raise ArithmeticError("predicted tail passed deadline")
    at = np.arange(c.cap+1)
    y = np.searchsorted(np.sort(t[t>=0]),at,side="right")/c.n
    if [int(x["time"]) for x in curve]!=list(range(len(curve))):
        raise ArithmeticError("broken forecast grid")
    a = np.array([float(x["lower"]) for x in curve])
    b = np.array([float(x["upper"]) for x in curve])
    gap = len(y)-len(a)
    lo = np.r_[a,np.full(gap,a[-1])]
    hi = np.r_[b,np.full(gap,float(p["establish"]))]
    diff = y-np.clip(y,lo,hi)
    worst = np.abs(diff).argmax()
    dkw = sqrt(log(2/.05)/(2*c.n))
    panel = sqrt(log(2*count/.05)/(2*c.n))
    total = data[:,-1,1]
    censored = (t<0)&(total>0)
    row = dict(**c.fields(),worst_round=worst,difference=diff[worst],gap=abs(diff[worst]),
               observed=y[worst],lower=lo[worst],upper=hi[worst],
               through_cap=y[-1],censored=censored.sum(),eventual=float(p["establish"]),
               dkw=dkw,panel_dkw=panel,flag=int(abs(diff[worst])>dkw),
               panel_flag=int(abs(diff[worst])>panel))
    # Observations outside the exact inversion range share the last lower
    # bound and the eventual upper bound. Store the full empirical CDF.
    return row,[dict(cell=c.name,curve=c.curve,time=j,observed=y[j],difference=diff[j])
                for j in at]


def comparisons(data):
    index = {(row["case"],row["power"],row["setting"],row["metric"]):row for row in data}
    for changed,ref in [("biased","many"),("single","many"),("first_blank","base"),
                        ("loss","many"),("ordered","many"),("collision","many")]:
        for (key,power,setting,metric),right in index.items():
            if key!=ref:
                continue
            left = index[changed,power,setting,metric]
            if left["se"] is None or right["se"] is None:
                continue
            obs = left["observed"]-right["observed"]
            se = hypot(left["se"],right["se"])
            pred = None
            if None not in (left["target"],right["target"]):
                pred = left["target"]-right["target"]
            diff = obs-pred if pred is not None else None
            yield dict(changed=changed,reference=ref,power=power,setting=setting,metric=metric,
                       observed=obs,se=se,low=obs-1.96*se,high=obs+1.96*se,
                       target=pred,difference=diff,z=diff/se if se and diff is not None else None)


def pooled(data):
    groups = defaultdict(list)
    for x in data:
        if x["difference"] is not None:
            for tag in (x["power"],"all"):
                groups[x["scope"],tag,x["setting"],x["metric"]].append(x)
    for (scope,power,setting,metric),z in groups.items():
        largest = max(z,key=lambda x:abs(x["difference"]))
        diffs = np.array([e["difference"] for e in z])
        yield dict(scope=scope,power=power,setting=setting,metric=metric,cells=len(z),
                   mae=abs(diffs).mean(),signed=diffs.mean(),maximum=abs(diffs).max(),
                   worst=largest["cell"],zero_se=sum(e["se"]==0 for e in z),
                   flags=sum(e["flag"] or 0 for e in z))


def run():
    cfg,cells = design()
    pred = {r["cell"]:r for r in rows("predictions")}
    curves = defaultdict(list)
    for r in rows("calendar"):
        curves[r["curve"]].append(r)
    forecasts = sum(c.growing for c in cells)
    scores,events,calendar,paths = [],[],[],[]
    for c in cells:
        x = load(c)
        p = pred[c.name]
        if c.curve!=p["curve"] or int(p["n"])!=c.n or c.cap!=int(p["cap"]):
            raise ArithmeticError("different forecast conditions")
        terms,cuts = score(c,x,p)
        scores.extend(terms)
        events.extend(cuts)
        if c.growing:
            result,series = clock(c,x,p,curves[c.curve],forecasts)
            calendar.append(result)
            paths.extend(series)
    for name,content in (("scores",scores),("events",events),("comparisons",comparisons(scores)),
                         ("summary",pooled(scores)),("timing",calendar),("empirical",paths)):
        table(OUT/(name+".csv"),content)


if __name__=="__main__":
    run()
