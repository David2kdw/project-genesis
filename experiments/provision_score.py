"""H3a census, directed contrasts and compact per-history endpoints."""
from __future__ import annotations

import numpy as np

from .common import table
from .provision_plan import OUT,design
from .provision_sample import load


def mean_se(v):
    return v.mean(),v.std(ddof=1)/np.sqrt(len(v))


def evaluate():
    cfg,cells = design()
    frac = cfg["fraction"]
    rows,tests = [],[]
    key_data = {}
    raw = {}
    for c in cells:
        d,z = load(c)
        raw[c.name()] = z[:,-1].copy()
        K = c.K
        for i,T in enumerate(c.times):
            a = {k:v[:,i] for k,v in d.items()}
            n = a["active"]
            live = n>0
            high = n>=K*frac
            density = n/K
            div = a["concentration"][live]
            rate,se = mean_se(high)
            value,error = mean_se(density)
            norg = a["origins"]
            first = z[:,i,0].astype(float)
            row = dict(case=c.case,arm=c.arm,K=K,T=T,n=c.n,
                       high=high.sum(),rate=rate,mcse=se,extinct=(~live).sum(),
                       mean_density=value,density_mcse=error,minimum=n.min(),maximum=n.max(),
                       origins=norg.mean(),single=(norg==1).sum(),retained=(norg==c.users.k).sum(),
                       first_label=first.mean()/K,
                       first_share_alive=(first[live]/n[live]).mean() if div.size else None,
                       hhi_alive=div.mean() if div.size else None,
                       prior_active=a["current"].mean()/K,cross=a["cross"].mean()/K,
                       exposed_foreign=a["foreign"].mean()/K,
                       exposed_compatible=a["foreign_matching"].mean()/K,
                       compatible=a["matched"].mean()/K,harmful=a["incompatible"].mean()/K,
                       viable=a["viable"].mean()/K,
                       exposures=a["sum_visible"].mean()/K,
                       advantage=a["sum_advantage"].mean()/K,work=a["sum_work"].mean()/K,
                       visits=a["sum_visits"].mean()/K)
            rows.append(row)
            key_data[c.case,c.arm,K,T] = row
    for (case,arm,K,T),v in key_data.items():
        variants = {"public":{"open":["own","group","across","blank"]},
                    "conflict":{"open":["own","blank"]}}
        name = "matrix" if case=="directed" else case
        matched = {name:[name+"_shuffle",name+"_uniform","open"],
                   name+"_shuffle":[name+"_uniform"]}
        for other in variants.get(case,matched).get(arm,()):
            z = key_data[case,other,K,T]
            tests.append(dict(case=case,K=K,T=T,n=v["n"],left=arm,right=other,
                              rate=v["rate"]-z["rate"],mcse=np.hypot(v["mcse"],z["mcse"]),
                              density=v["mean_density"]-z["mean_density"],
                              density_mcse=np.hypot(v["density_mcse"],z["density_mcse"]),
                              advantage=v["advantage"]-z["advantage"]))
    table(OUT/"census.csv",rows)
    table(OUT/"contrasts.csv",tests)
    np.savez_compressed(OUT/"endpoints.npz",**raw)


if __name__=="__main__":
    evaluate()
