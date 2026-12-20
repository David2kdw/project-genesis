"""Conditional signed-vote audit and independent legacy experiment."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path

import numpy as np

from genesis.cohorts import Cohorts
from genesis.policies import Change,Habitat,Policies

from .common import read,table
from .forks import contrast
from .legacy import GAPS,ARMS,forecast,returners


def past(h,seed):
    base=Cohorts(h,seed,256,"prior")
    for _ in range(120):
        base.step(measure=False)
    return base


def signed_distribution(readable,mean):
    """P(sum of independent values in {-1,0,+1}), conditional on prehistories."""
    out=np.ones(1)
    for p,m in zip(readable,mean):
        weights=np.array([.5*(p-m),1-p,.5*(p+m)])
        if weights.min() < -1e-12:
            raise ArithmeticError("invalid vote probabilities")
        out=np.convolve(out,np.maximum(0.,weights))
    support=np.arange(-len(mean),len(mean)+1)
    out/=out.sum()
    np.testing.assert_allclose(support@out,mean.sum(),atol=1.e-9)
    np.testing.assert_allclose((support-mean.sum())**2@out,(readable-mean**2).sum(),atol=1.e-8)
    return support,out


def first_checks(params):
    h,seed=params
    base=past(h,seed)
    live=base.counts.sum(axis=1)>0
    empty=base.fork("interruption",schedule=(Change(120,reset=True),))
    outcomes={}
    for g in GAPS:
        f=forecast(base,g)
        while empty.t<120+g:
            empty.step(measure=False)
        first=returners(empty,"retain",.75).step().values
        outcomes[g]=np.stack([f["readable"][live],f["delta_p"][live]/.375,
                              (first["expected_match"][live]-.5)/.375])
    return outcomes


def repeat(params):
    h,seed=params
    base=past(h,seed)
    live=base.counts.sum(axis=1)>0
    empty=base.fork("interruption",schedule=(Change(120,reset=True),))
    for _ in range(4):
        empty.step(measure=False)
    values={}
    for enabled in [True,False]:
        for arm in ARMS:
            run=returners(empty,arm,0.)
            if not enabled:
                run=run.fork("locked",())
                run.habitat=replace(run.habitat,mutation_record=0.)
                run.policies=Policies(run.habitat)
            path=[]
            for _ in range(60):
                step=run.step(measure=False)
                path.append(step.values["next_n"][live])
            values[enabled,arm]=np.stack(path)
    for arm in ARMS:
        np.testing.assert_array_equal(values[False,arm],values[False,"delete"])
    return {key:x[-1]>0 for key,x in values.items()}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    ref=Habitat.from_dict(read("configs/evolution.json")["habitat"])
    checks,confirmation=[],[]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i,q in enumerate([.01,.12,.8]):
            h=replace(ref,rule=replace(ref.rule,switch=q))
            results=list(pool.map(first_checks,[(h,1320000+i*1000+b) for b in range(16)]))
            for g in GAPS:
                p,m,x=np.concatenate([r[g] for r in results],axis=1)
                support,probs=signed_distribution(p,m)
                total=round(x.sum())
                dev=np.abs(support-m.sum())>=abs(total-m.sum())-1.e-11
                sd=np.sqrt((p-m**2).sum())
                checks.append(dict(q=q,gap=g,worlds=len(m),nonzero=(x!=0).sum(),
                                   observed=total,expected=m.sum(),sd=sd,z=(total-m.sum())/sd,
                                   absolute_tail=probs[dev].sum()))
        h=replace(ref,rule=replace(ref.rule,switch=.01))
        samples=list(pool.map(repeat,[(h,1360000+b) for b in range(64)]))
        data={key:np.concatenate([b[key] for b in samples]) for key in samples[0]}
        for enabled in (True,False):
            for name in ("retain","invert"):
                x,y=data[enabled,name],data[enabled,"delete"]
                result=contrast(x,y,False)
                confirmation.append(dict(variation=enabled,arm=name,original=64*256,eligible=len(x),
                                         **result))
    out=Path("results/legacy")
    table(out/"conditional.csv",checks)
    table(out/"replication.csv",confirmation)


if __name__=="__main__":
    main()
