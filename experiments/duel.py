"""B3c audit of a published critical-point fit with two independent solvers."""
from __future__ import annotations

import math
import os
import subprocess
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from scipy.special import beta

from .common import table


def exact(size, loss):
    """Rational direct backward equations from encounter and switch probabilities."""
    n=size
    # Each row has state index 2(k-1)+j, j=0 good. Time in generations.
    a=[[F(int(i==j)) for j in range(2*n)]+[F(1,n)] for i in range(2*n)]
    s0=loss/(1-loss/2)+F(2,5)
    for i,row in enumerate(a):
        k=1+i//2
        for j in (0,1):
            switch=F(1,n) if j!=i%2 else 1-F(1,n)
            # Draw two distinct elements, in order.
            both=F(k,n)*F(k-1,n-1)
            mixed=2*F(k,n)*F(n-k,n-1)
            win=F(1,2)+(s0+(1-2*j)*F(2,5))/4
            up=mixed*win*(1-loss)
            down=mixed*(1-win)+both*loss
            for target,p in ((k+1,up),(k-1,down),(k,1-up-down)):
                if p and target>0:
                    row[2*(target-1)+j]-=p*switch
    for i in range(2*n):
        d=a[i][i]
        a[i]=[z/d for z in a[i]]
        for j in range(2*n):
            if j!=i and a[j][i]:
                w=a[j][i]
                a[j]=[x-w*y for x,y in zip(a[j],a[i])]
    def answer(k):
        z=(a[2*(k-1)][-1]+a[2*k-1][-1])/2
        return math.log(float(z))
    return answer(n),answer(n//2)


def critical_constant(variance_half, crowding, rate):
    return beta(1/3,1/3)/2*(rate**2/(variance_half*crowding))**(1/3)


def theory(loss):
    return critical_constant(2*(1-loss)/(2-loss),loss,1.)


def compile_solver():
    root=Path(".build")
    root.mkdir(exist_ok=True)
    dest=root/"duel"
    subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-O3","-Wall","-Wextra",
                    "-Wpedantic",str(Path(__file__).with_suffix(".cpp")),"-o",str(dest)],check=True)
    return str(dest)


def computed(binary,design,extended=False):
    # One permanent input stream in each run. No flags with relaxed floating-point semantics.
    data="".join(f"{n} {v}\n" for n,v in design)
    args=[binary]+(["--extended"] if extended else [])
    res=subprocess.run(args,input=data,text=True,capture_output=True,check=True)
    values={}
    for row in res.stdout.splitlines():
        n,v,full,half,err,scale=row.split()
        values[int(n),float(v)]=tuple(map(float,(full,half,err,scale)))
    if set(values)!=set(design):
        raise ArithmeticError("incomplete output from descent solver")
    return values


def main():
    dest=Path("results/scaling")
    small=[2,3,4,5,8,12,16]
    window=np.rint(np.geomspace(20_000,1_000_000,21)).astype(int).tolist()
    wide=[2**i for i in range(6,28)]
    design=[(n,v) for n in sorted(set(small+window+wide)) for v in (.1,.2)]
    binary=compile_solver()
    double=computed(binary,design)
    reference=computed(binary,design,extended=True)
    audit=[]
    for n,v in design:
        a,b,e,s=reference[n,v]
        x,y,d,z=double[n,v]
        u,w=exact(n,F(str(v))) if n in small else (None,None)
        diff=max(abs(a-x),abs(b-y))
        diff_rational=max(abs(a-u),abs(b-w)) if n in small else None
        if diff>1.e-7 or (diff_rational is not None and diff_rational>1.e-11):
            raise ArithmeticError(f"disagreement of solvers at N={n}, v={v}, {diff}, {diff_rational}")
        audit.append(dict(capacity=n,loss=v,extended_ln_full=a,extended_ln_half=b,
                          double_diff=diff,exact_diff=diff_rational,max_row_error=max(e,d),
                          log_rescale=s,exact_ln_full=u,exact_ln_half=w))
    table(dest/"encounter_check.csv",audit)
    points,fits=[],[]
    for v in (.1,.2):
        for grid,ns in [("figure_window",window),("powers_of_two",wide)]:
            xx=np.log(ns)
            yy=np.log([reference[n,v][0] for n in ns])
            y0=theory(v)
            for i,n in enumerate(ns):
                ln_t=reference[n,v][0]
                slope=(yy[i]-yy[i-1])/(xx[i]-xx[i-1]) if i else None
                points.append(dict(grid=grid,loss=v,capacity=n,ln_N=xx[i],ln_ln_mean=yy[i],
                                   ln_mean=ln_t,effective_slope=slope,
                                   coefficient=ln_t/n**(1/3),predicted=y0,
                                   departure=ln_t-y0*n**(1/3)))
            for offset in ([0] if grid=="figure_window" else [0,-10,-5,-3]):
                slope,intercept=np.polyfit(xx[offset:],yy[offset:],1)
                fits.append(dict(grid=grid,loss=v,minimum=ns[offset],maximum=ns[-1],
                                 points=len(ns[offset:]),slope=slope,intercept=intercept))
    table(dest/"encounter.csv",points)
    table(dest/"encounter_fits.csv",fits)


if __name__=="__main__":
    main()
