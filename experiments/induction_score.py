"""H2e. Evaluate accuracy forecasts with shared-history risk errors."""
from __future__ import annotations

import csv

import numpy as np

from .audience_sample import FIELDS
from .audience_score import errors
from .common import table
from .induction_plan import OUT,cases
from .induction_sample import RAW


def evaluate():
    with (OUT/"predictions.csv").open(encoding="utf8") as f:
        predictions = {(r["case"],int(r["T"]),r["obs"]):r for r in csv.DictReader(f)}
    outcomes,summary,bits = [],[],[]
    risk = {}
    for c in cases()[1]:
        with np.load(RAW/(c.name()+".npz"),allow_pickle=False) as f:
            sample = f["data"]
            assert sample.shape==(2,c.n,len(c.checks),len(FIELDS))
            assert np.array_equal(f["times"],c.checks)
        calls = []
        fs = []
        for i,t in enumerate(c.checks):
            for key in ("ticket","people"):
                r = predictions.pop((c.name(),t,key))
                f = {k:float(v) for k,v in r.items() if k not in ("case","obs")}
                v = sample[:,:,i,FIELDS.index(key)]
                cut = c.obs_prediction(t,key)["cut"]
                if not np.isclose(f["cut"],cut,rtol=1.e-9):
                    raise ArithmeticError("decision differs from prediction")
                hit = c.direction*(v-cut)>0.
                hit[0] = ~hit[0]
                y = hit.astype(float)
                calls.append(y)
                fs.append(f)
                bits.append(np.packbits(hit.ravel(),bitorder="little"))
                outcomes.append(dict(case=c.name(),k=c.model.k,K=c.K,side=c.direction,T=t,obs=key,
                                 **errors(y,f["accuracy"]),late=f["late"],mean_only=f["mean_only"],
                                 alt_mean=v[1].mean(),mean_se=v[1].std(ddof=1)/np.sqrt(c.n),
                                 pred_mean=f["mean"],late_mean=f["late_mean"],
                                 alt_variance=v[1].var(ddof=1),pred_variance=f["variance"],
                                 late_variance=f["late_variance"],sens=y[1].mean(),spec=y[0].mean(),
                                 all_labels=(sample[1,:,i,FIELDS.index("alive")]==c.model.k).sum()))
        for comparator in ("late","mean_only"):
            a,b = (np.array([r[key] for r in fs])[:,None,None] for key in (comparator,"accuracy"))
            # Each arm enters with weight 1/2. First average all correlated
            # observations on one history, then use independent histories.
            gain = (a*a-b*b-2*(a-b)*np.stack(calls)).mean(0)
            risk[c.name(),comparator] = (gain.mean(),gain.var(axis=1,ddof=1).sum()/(4*c.n))
    if predictions:
        raise ArithmeticError("missing outcome")
    for side in (0,1,-1):
        q = [r for r in outcomes if not side or r["side"]==side]
        names = sorted({r["case"] for r in q})
        for key,col,mean in (("finite","forecast","pred_mean"),("late","late","late_mean"),
                             ("mean_only","mean_only","pred_mean")):
            e = np.array([abs(r[col]-r["value"]) for r in q])
            h = [abs(r[mean]-r["alt_mean"]) for r in q]
            ref = np.array([abs(r["forecast"]-r["value"]) for r in q])
            delta,se = 0.,0.
            if key!="finite":
                x,v = np.array([risk[name,key] for name in names]).T
                delta,se = x.mean(),np.sqrt(v.sum())/len(v)
                check = np.mean(e*e-ref*ref)
                if abs(check-delta)>1.e-13:
                    raise ArithmeticError("inconsistent risk gain")
            summary.append(dict(side=side,model=key,n=len(q),mae=e.mean(),largest=e.max(),
                                score_mae=np.mean(h),finite_better=(e>ref).sum(),
                                excess_squared_error=delta,mcse=se))
    table(OUT/"scores.csv",outcomes)
    table(OUT/"summary.csv",summary)
    np.savez_compressed(OUT/"correct.npz",bits=np.array(bits))


if __name__=="__main__":
    evaluate()
