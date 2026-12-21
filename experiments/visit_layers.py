"""Sensitivity of bounded layers to transient eligible fields."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from genesis.assignment import ratio,layers
from genesis.centered import sizes,C,Z2
from genesis.finite import integer
from genesis.randomness import stream
from .common import table
from .visit_sharp import library,OUT,FAMILIES as ORIGINAL,SURVEYS,COLUMNS,REPS,BUDGETS

SEED = 4103751
P = .4
FAMILIES = (*ORIGINAL,"mix003","mix001")
EXCEPTIONS = dict(once=1.,mixed=.01,mix003=.003,mix001=.001)
SETTINGS = ("q2","q4","q8","q16","eps001","eps01")


def choice(b,setting):
    if setting not in SETTINGS:
        raise ValueError("unknown setting")
    return int(setting[1:]) if setting[0]=="q" else ratio(b,{"eps001":.001,"eps01":.01}[setting])


def name(family,b,setting):
    return f"{family}_{b}_{setting}"


def sample(family,b,setting,reps=REPS):
    b = integer(b,"budget",4,10**7)
    reps = integer(reps,"repetitions",1,10**6)
    f = FAMILIES.index(family)
    a = stream(SEED,name(family,b,setting),"design")
    z = stream(SEED,name(family,b,setting),"signals")
    s = sizes(b)
    m = layers(s.cap,choice(b,setting))
    d = np.array(m.demand,np.int64)
    data = np.empty((reps,4))
    with a.bit_generator.lock,z.bit_generator.lock:
        result = library().survey(a.bit_generator.ctypes.bit_generator,
                 z.bit_generator.ctypes.bit_generator,f,len(SURVEYS),P,
                 b,s.cap,s.longest,s.radius,s.starts,s.waits,s.rounds,Z2,C,
                 m.q,d,reps,data)
    if result or not np.isfinite(data).all() or np.any(data<0.) or np.any(data[:,1]!=b):
        raise ArithmeticError("survey failed or cost error")
    if np.any(data[:,2]<1) or np.any(data[:,2]+data[:,3]>b):
        raise ArithmeticError("inconsistent number of fields")
    return data,m


def job(params):
    family,b,setting = params
    v,m = sample(*params)
    est = np.minimum(v[:,0],1.)
    e = EXCEPTIONS.get(family,0.)
    k = m.cap
    expected = P*((1.-e)*k/(k+1)+e*k/(m.demand[k]+1))
    row = dict(family=family,budget=b,setting=setting,q=m.q,layers=len(m.limits),
               cap=k,last=m.limits[-1],fraction=P,transient=e,reps=len(est),predicted=expected)
    for mark,x in dict(estimate=est,raw=v[:,0],mse=(est-P)**2,fields=v[:,2],
                       discarded=v[:,3],clipped=est>=1.).items():
        row[mark] = x.mean()
        row[mark+"_se"] = x.std(ddof=1)/np.sqrt(len(x))
    return name(*params),v,row


def main(workers):
    library()
    cases = [(f,b,r) for b in BUDGETS for f in FAMILIES for r in SETTINGS]
    archive = dict(columns=COLUMNS)
    rows = []
    with ProcessPoolExecutor(workers) as pool:
        for i,(key,data,row) in enumerate(pool.map(job,cases),1):
            archive[key] = data
            rows.append(row)
            if i%6==0:
                print(i,len(cases),key,flush=True)
    table(OUT/"layers.csv",rows)
    np.savez_compressed(OUT/"layers.npz",**archive)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=1)
    main(parser.parse_args().workers)
