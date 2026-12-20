"""Cross-check G's grouped sampling against a physical site model on new seeds."""
from __future__ import annotations

from dataclasses import replace

import numpy as np

from genesis.assembly import Scheme
from genesis.assembly_trace import history
from genesis.randomness import stream
from .assembly import as_dict, simulate
from .common import table

CFG = Scheme(d=3,local=.92,writer=.65,reader=.73,loss=.18,reader_law=(.6,.3,.1))
CASES = [
    ("three",72,CFG,"matching"),
    ("colliding",72,CFG,"collision"),
    ("no_first",50,replace(CFG,d=2,reader_law=(.85,.15),local=.72,keep=0.,
                           linked=1.2,simultaneous=0.),"matching"),
    ("uniform",48,Scheme(writer=.43,reader=.6,local=.35,penalty=0.,loss=.08),"matching")
]
METRICS = ("active","bare","writer","reader","complete","aligned","one_offset",
           "origins","largest","birth_simultaneous","birth_reader","birth_writer",
           "viable","held","occupied","cross","compatible","positive","negative",
           "valid_j","matched_j","same_origin","other_valid","cross_now","compatible_now")
TIMES = [1,4,16]
N = 2048


def reference(z):
    """Retain the final empty census when a direct case ends early."""
    data = []
    for t in TIMES:
        q = z["census"][min(t,len(z["census"])-1)]
        a = q["detail"]
        ids = np.array(a["origin"])
        prior = np.array(a["mark_origin"])
        used = (np.array(a["mark_offset"])>=0)&(ids>0)
        correct = used&(np.array(a["mark_offset"])==a["reader"])
        same = used&(ids==prior)
        other = used&(prior==0)
        fields = dict(**q,valid_j=used.sum(),matched_j=correct.sum(),same_origin=same.sum(),
                      other_valid=other.sum(),cross=q["total_cross"],cross_now=q["contacts"],
                      occupied=q["placed"],compatible_now=q["compatible"])
        fields["compatible"] = q["total_compatible"]
        for k in ("simultaneous","reader","writer"):
            fields["birth_"+k] = sum(y["time"]<=t and y["route"]==k for y in z["origins"])
        data.append([fields[k] for k in METRICS])
    return data


def validate(cases=CASES, n=N, native=N, base=9654032, seed=11003212):
    for name,K,rule,service in cases:
        direct = np.array([reference(history(rule,K,base+i,TIMES[-1],detail=True,
                                              placement_rule=service)) for i in range(n)])
        rows = simulate(stream(seed,name),rule,K,native,TIMES[-1],times=TIMES,placement=service)
        # All census variables zero after death except cumulative counters.
        z = np.where(rows[:,:-1,:1]<0,rows[:,-1:,:],rows[:,:-1])
        sim = as_dict(z)
        for j,t in enumerate(TIMES):
            for k,metric in enumerate(METRICS):
                x,y = direct[:,j,k],sim[metric][:,j]
                se = np.sqrt(x.var(ddof=1)/n+y.var(ddof=1)/native)
                diff = x.mean()-y.mean()
                if se==0 and diff!=0:
                    raise ArithmeticError((name,t,metric))
                record = dict(case=name,capacity=K,n=n,time=t,metric=metric,direct=x.mean(),
                           grouped=y.mean(),se=se,z=diff/se if se else "")
                if native!=n:
                    record.update(n_grouped=native,se_direct=x.std(ddof=1)/np.sqrt(n),
                                  se_grouped=y.std(ddof=1)/np.sqrt(native))
                yield record
        print(name,flush=True)


if __name__=="__main__":
    table("results/assembly/check.csv",validate())
