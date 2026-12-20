"""F5b. Compare the full mark census against the singular two-mode law."""
from __future__ import annotations

from itertools import product
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from sympy import Rational as Q, diff

from .common import table
from .offer_forecast import PATH
from .offer_proof import A,B,H,J,U,V,W,R2W
from genesis.conventions import moments
from genesis.offers import census_update, critical_loss
from genesis.offer_time import boundary, gap
from genesis.slow import delay, reduced, slow_scores, components, C0, loss_coefficient

TIMES = np.array([.1,.5,1,2,4,8,16])
ERRORS = (.02,.01,.005,.003,.001,.0005)
OPENINGS = ("aligned","fair","mixture","independent")
SERVICES = ("collision","reciprocal")


def slope():
    lam = (R2W/W)**Q(1,2)/V
    rho = V*(A+J*lam+((A-J*lam)**2+4*B*H*lam)**Q(1,2))/2
    if rho.subs(U,0)!=1 or diff(rho,U).subs(U,0)!=0:
        raise ArithmeticError("not a quadratic approach")
    return -diff(rho,U,2).subs(U,0)/2


def opening(rule, name):
    g = gap(rule)
    if name in ("fair","aligned"):
        return rule.founders(float(name=="aligned"))
    if name=="mixture":
        a,b = components()
        return 24*g*(.675*a+.325*b)
    if name=="independent":
        return rule.founders(.6,density=24*g)
    raise ValueError("unknown start")


def run_full(conditions):
    lines = []
    for i,(u,opening_name,service) in enumerate(conditions):
        rule = boundary(u)
        times = np.rint(TIMES/gap(rule)).astype(int)
        x = opening(rule,opening_name)
        h,p = rule.shares()
        mut = np.kron(rule.mutation,rule.mutation)
        lines.append(f"{i} {SERVICES.index(service)} {len(times)+1}")
        for arr in (x,mut,h,p):
            lines.append(" ".join(format(q,".17g") for q in arr.ravel()))
        lines.append("1 "+" ".join(map(str,times)))
    with TemporaryDirectory() as folder:
        binary = Path(folder)/"slow"
        subprocess.run([os.getenv("CXX","c++"),"-Wall","-Wextra","-std=c++17","-O3",
                        str(Path(__file__).with_name("slow_census.cpp")),"-o",str(binary)],check=True)
        out = subprocess.check_output([binary],input="\n".join(lines)+"\n",text=True)
    data = np.fromstring(out,sep=" ").reshape(len(conditions),1+len(TIMES),14)
    if not np.all(data[:,:,0]==np.arange(len(conditions))[:,None]):
        raise ArithmeticError("condition alignment")
    return data


def measure():
    conditions = list(product(ERRORS,OPENINGS,SERVICES))
    data = run_full(conditions)
    rows, fits, rates = [],[],[]
    d = slope()
    for service in SERVICES:
        kappa = loss_coefficient(service)
        a,z = delay(service)
        for u in ERRORS:
            g = gap(boundary(u))
            rates.append(dict(service=service, error=u, gap=g, rounds=1/g, slope=str(d),
                              ratio=g/u**2, delay48=a, final_tilt=z,
                              tail=1/critical_loss(boundary(u),service), tail_limit=1/(C0*kappa)))
    for case,(u,start,service) in enumerate(conditions):
        law = boundary(u)
        base = opening(law,start)
        g = gap(law)
        k = loss_coefficient(service)
        loss = critical_loss(law,service)
        exact = data[case,:,2:].reshape(-1,2,2,3)
        error = np.max(abs(exact[0]-census_update(law,base,service)))
        if error>1.e-14 or np.min(exact)<-1.e-14:
            raise ArithmeticError("inconsistent census")
        masses = np.stack([moments(z) for z in exact[1:]])
        n, tilt = masses[:,0], masses[:,4]/masses[:,0]
        times = data[case,1:,1].astype(int)
        s = times*g
        if np.any(np.abs(s-TIMES)>.501*g):
            raise ArithmeticError("incorrect time")
        tot,sgn = slow_scores(base/g)
        initial = dict(total=np.inf if start in ("aligned","fair") else tot,
                       tilt=sgn/tot)
        projected = reduced(s,service,**initial)
        y = projected[:,0]*g
        target = dict(tail=1/(times*loss), raw=y, adjusted=y*(C0*k)/loss)
        label = dict(error=u,opening=start,service=service)
        fits.append(dict(**label, one_step=error,
                         dt=np.max(np.abs(tilt-projected[:,1])),
                         **{k:np.max(np.abs(arr/n-1)) for k,arr in target.items()}))
        for j,t in enumerate(times):
            rows.append(dict(**label,nominal=TIMES[j],scaled=s[j],rounds=t,
                             n=n[j],product=t*n[j],inv_scaled=g/n[j],
                             actual_bias=tilt[j],pred_bias=projected[j,1],
                             **{k:t*arr[j] for k,arr in target.items()}))
    table(PATH/"slow.csv",rows)
    table(PATH/"slow_errors.csv",fits)
    table(PATH/"gap.csv",rates)


if __name__=="__main__":
    measure()
