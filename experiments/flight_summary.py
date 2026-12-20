"""D1a. Report all analyses on the full planned design and the selected samples."""
import csv

import numpy as np

from .common import table
from .flights import CUT,OUT,TRIMS,eligible


def level(data):
    valid = np.isfinite(data)
    n = valid.sum(axis=1)
    units = np.divide(np.nansum(data,axis=1),n,out=np.zeros(len(data)),where=n>0)
    return dict(n=int((n>0).sum()),observed=int(n.sum()),
                available=units[n>0].mean() if (n>0).any() else "",
                complete=units[n==data.shape[1]].mean() if (n==data.shape[1]).any() else "",
                lower=np.nansum(data)/data.size,upper=(np.nansum(data)+data.size-n.sum())/data.size)


def summarize(rows):
    grouped = {}
    for r in rows:
        grouped.setdefault((r["spec"],r["arm"]),[]).append(r)
    levels,changes,gaps = [],[],[]
    for spec,_ in sum(TRIMS.values(),[]):
        for arm in ("chain","pair","solo"):
            part = grouped[spec,arm]
            if len({(x["unit"],x["block"],x["trial"]) for x in part})!=600:
                raise ArithmeticError("incomplete treatment")
            for rule in CUT:
                ok = [r for r in part if eligible(r,rule)]
                for take in (1,3):
                    keys = dict(spec=spec,arm=arm,rule=rule,window=take)
                    for metric in ("individual","center"):
                        x = np.full((5,10,take),np.nan)
                        for r in ok:
                            j = int(r["trial"])-13+take
                            if j>=0:
                                x[int(r["block"])-1,int(r["unit"])-1,j] = float(r[metric])
                        ends = []
                        for i,v in enumerate(x,1):
                            d = level(v)
                            levels.append(dict(**keys,metric=metric,block=i,**d))
                            ends.append(d)
                        lo,hi = ends[0],ends[-1]
                        common = np.isfinite(x[[0,4]]).any(axis=2).all(axis=0)
                        y = np.nanmean(x[-1,common],axis=1)-np.nanmean(x[0,common],axis=1)
                        available = hi["available"]-lo["available"] if hi["n"] and lo["n"] else ""
                        changes.append(dict(**keys,metric=metric,n=int(common.sum()),
                                            positive=int((y>0).sum()),available=available,
                                            paired=y.mean() if len(y) else "",
                                            zero=hi["lower"]-lo["lower"],
                                            lower=hi["lower"]-lo["upper"],
                                            upper=hi["upper"]-lo["lower"]))
                for segment,left in (("all",1),("last",12)):
                    pairs = [r for r in ok if int(r["subjects"])==2 and int(r["trial"])>=left]
                    if not pairs:
                        continue
                    a,b,c,d = np.array([[float(r[k]) for r in pairs] for k in
                                       ("individual","center","delta2","cancellation")])
                    gaps.append(dict(spec=spec,arm=arm,rule=rule,scope=segment,n=len(pairs),
                                     mean_delta2=np.mean(c),mean_cancellation=np.mean(d),
                                     mean_gap=(b-a).mean(),n_positive=int((b>a).sum()),
                                     min_gap=np.min(b-a),max_gap=np.max(b-a)))
    table(OUT/"levels.csv",levels)
    table(OUT/"changes.csv",changes)
    table(OUT/"aggregation.csv",gaps)


if __name__=="__main__":
    with (OUT/"measures.csv").open(encoding="utf8",newline="") as f:
        summarize(list(csv.DictReader(f)))
