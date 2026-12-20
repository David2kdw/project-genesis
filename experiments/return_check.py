"""C3c/d. Check finite generation predictions, parity and spectral asymptotics."""
from __future__ import annotations

import csv
import math
from collections import defaultdict
from decimal import Decimal, localcontext

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.stats import binomtest

from genesis.alternating import ReturnLaw, optimal, saddle
from .common import table
from .return_paths import OUT,cases


def read(name):
    with (OUT/name).open(newline="") as f:
        return list(csv.DictReader(f))


def comparison(n,k,target):
    eligible = n*min(target,1-target)>=10
    sd = math.sqrt(n*target*(1-target))
    return dict(observed=k/n,expected=target,successes=k,
                z=(k-n*target)/sd if eligible else "",
                binomial_p=binomtest(k,n,target).pvalue)


def counts():
    events = read("events.csv")
    for i,late,beta,n in cases():
        rows = [r for r in events if int(r["case"])==i]
        assert sum(int(r["count"]) for r in rows)==n
        for g in (1,2,5,10,20):
            k = sum(int(r["count"]) for r in rows if int(r["capped_depth"])>=g)
            if late:
                predicted = (-math.expm1(-5*beta))**g
            else:
                predicted = math.exp(ReturnLaw(beta,4*beta).log_tail(g,1e-12))
            yield dict(case=i,n=n,late=int(late),rate=beta,g=g,
                       **comparison(n,k,predicted))


def means():
    for row in read("unbounded.csv"):
        rate = float(row["rate"])
        law = ReturnLaw(rate,4*rate)
        z = law.z
        second = -math.expm1(-law.u)+math.exp(-law.u)*(z+z*z+z**3/3)
        sd = math.sqrt((second-law.mean**2)/int(row["n"]))
        yield dict(**row,expected=law.mean,analytic_se=sd,
                   mean_z=(float(row["mean"])-law.mean)/sd,
                   conditional_extra=2*(z-1+math.exp(-z))/(-math.expm1(-z))**2)

def parity():
    for r in read("replicates.csv"):
        z = float(r["z"])
        law = ReturnLaw(z*float(r["alpha"]),z)
        expected = dict(even=law.even,positive_even=law.even-math.exp(-law.u-z),
                        mean=law.mean,pgf_negative=law.pgf(-.5),
                        pgf_positive=law.pgf(.75))[r["metric"]]
        n = int(r["n"])
        if r["metric"] in ("even","positive_even"):
            valid = min(expected,1-expected)*n>=10
            se = math.sqrt(expected*(1-expected)/n)
        else:
            valid = float(r["se"])>0.
            se = float(r["se"])
        yield dict(**r,expected=expected,used_se=se,
                   residual=(float(r["observed"])-expected)/se if valid else "")


def short_counts():
    hist = defaultdict(dict)
    for row in read("histogram.csv"):
        hist[int(row["i"])][int(row["depth"])] = int(row["count"])
    for r in read("replicates.csv"):
        if r["metric"]!="even":
            continue
        z = float(r["z"])
        i,n = int(r["i"]),int(r["n"])
        law = ReturnLaw(z*float(r["alpha"]),z)
        assert sum(hist[i].values())==n
        for depth,mass in enumerate(law.coefficients(9)):
            hits = hist[i].get(depth,0)
            yield dict(i=i,depth=depth,n=n,**comparison(n,hits,float(mass)))


def random_walk():
    hist = {int(row["depth"]):int(row["count"])
            for row in read("histogram.csv") if int(row["i"])==20}
    for k in range(1,11):
        for g in (2*k,2*k+1):
            exact = math.exp(ReturnLaw(0.,40.).log_tail(g,1.e-12))
            half = math.comb(2*k,k)/4**k
            observed = sum(v for j,v in hist.items() if j>=g)/sum(hist.values())
            yield dict(g=g,pairs=k,half_line=half,finite=exact,
                       observed=observed,half_minus_finite=half-exact)


def integral(z,n,g):
    # Quadrature of the defining recursion, coordinates in [0,z].
    x = np.linspace(0,z,n+1)
    f = np.ones_like(x)
    for _ in range(g):
        f = -np.exp(x[::-1])*cumulative_trapezoid((np.exp(-x)*f)[::-1],
                                                   x[::-1],initial=0)
    return f[-1]


def check_spectrum():
    for z in (.4,1.8,4.4,8.,16.,40.):
        law = ReturnLaw(0.,z)
        for g in (5,10,20,40):
            with localcontext() as ctx:
                ctx.prec = 80
                mass = float(Decimal(1)-sum(law.coefficients(g-1)))
            modes = 16384 if g==5 else 1024
            logq,err = law.spectral(g,modes)
            spec = math.exp(logq)
            for n in (256,1024,4096,16384):
                numeric = integral(z,n,g)
                yield dict(z=z,g=g,modes=modes,spectral=spec,truncation_rel=err,
                           pgf=mass,pgf_rel=spec/mass-1,intervals=n,
                           integral=numeric,integral_rel=numeric/spec-1)


def sweep():
    for alpha in (0.05,.25,1.,3.):
        for g in (2,3,5,10,20,50,100,200,500,1000,10000,100000,
                  1000000,10000000,100000000,1000000000):
            z,logq = optimal(alpha,g)
            y,approx = saddle(alpha,g)
            yield dict(alpha=alpha,g=g,z=z,log_probability=logq,
                       y=y,leading_log=approx,z_over_y=z/y,
                       log_minus_leading=logq-approx)


def main():
    for name,func,key,field in [
        ("depth",counts,"z",""),("mean",means,"mean_z",""),
        ("parity",parity,"residual","even"),("short",short_counts,"z",""),
        ("walk",random_walk,"half_minus_finite",""),
        ("spectrum",check_spectrum,"pgf_rel",""),
        ("optima",sweep,"log_minus_leading","")]:
        rows = list(func())
        table(OUT/(name+".csv"),rows)
        selected = [r for r in rows if r[key]!="" and (not field or r["metric"]==field)]
        print(name,len(selected),max(abs(r[key]) for r in selected))


if __name__=="__main__":
    main()
