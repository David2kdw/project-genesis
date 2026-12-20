"""E2. Compare fully settled, debit-limited, relaxed and mean-work controls."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import product
from math import log
from pathlib import Path

from genesis.control import Control
from genesis.reserve import ideal
from genesis.reserve_exact import Ladder,ln_fraction
from genesis.settled import Settled,TopChain

from .common import table

OUT=Path("results/control")
SETTINGS=(("6/5",3),("4/3",3),("3/2",3),("7/4",3),("4/3",2),("3/2",4))
GRID=(*range(11),16,24,32,48,64,96,128)
MENUS=(1,2,4,16,64,256)


def decimal(x):
    """A printable linear scale where the number is not too large or small."""
    return float(x) if abs(x)<10**300 and (x==0 or abs(x)>Q(1,10**300)) else ""


def residual(x,c):
    """How many further zero-work cycles can the unused energy fund?"""
    n=0
    while c*x>=1:
        n+=1
        x*=c
    return n


def rescue(rule,ladder):
    leftovers=[(1-rule.p)*residual(rule.ratio**j,rule.c) if j<rule.k else Q(0)
               for j in range(ladder.capacity+1)]
    return ladder.reward(leftovers)[-1]


def scalar(rule):
    p=float(rule.p)
    theta,q=ideal([p,1-p],-log(float(rule.c)))
    return dict(ratio=str(rule.ratio),k=rule.k,p=p,load=-log(float(rule.c)),
                drift=(rule.k+1)*p-rule.k,theta=theta,risk_setting=q[0])


def relaxation(arg):
    (rr,k),n=arg
    r=Q(rr)
    rule=Control(r,k,r**n)
    fixed=Ladder(n,rule.p,k).full_mean()
    gap=rule.mean-rule.mean_first(rule.cap)
    if gap<=0 or fixed>=rule.mean or rule.allocation(rule.cap)!=(rule.cap,(rule.lam-1)*rule.cap):
        raise ArithmeticError("expected strict improvement at full capacity")
    return dict(**scalar(rule),units=n,usable=n*log(float(r)),last_unit=rule.m,top=rule.n,
                mean=decimal(rule.mean),log_mean=ln_fraction(rule.mean),log_fixed=ln_fraction(fixed),
                log_ratio=ln_fraction(rule.mean/fixed),log_first_gap=ln_fraction(gap),
                log_first_relative=ln_fraction(gap/rule.mean),strict=int(gap>0),
                base_fraction=float(rule.base/rule.mean),floor=1/256,
                debit_guarantee=float(rule.debit_bound('1/256')/rule.mean))


def comparisons(arg):
    (rr,k),n=arg
    r=Q(rr)
    units=n+k
    a=r**units
    rule=Settled(r,k,a)
    base=Ladder(n,rule.p,k)
    fixed=base.full_mean()
    salvage=rescue(rule,base)
    upper=Control(r,k,a).mean
    gap=rule.mean-rule.mean_first(a)
    if not (fixed<=fixed+salvage<=rule.mean<=upper and gap>0):
        raise ArithmeticError("equal-energy controls out of order")
    # A cushion of m units including the load, enough for the E2 proof and
    # a guaranteed factor of at least one half if the store is big enough.
    m=k
    while True:
        eps=1/(rule.c*r**m)
        if eps<=min(Q(1,2),1/(rule.c*rule.lam**(k+1)),(1-rule.p)/(2-rule.p)):
            break
        m+=1
    bounded=""
    if m<=units:
        low=Control(r,k,r**(units-m)).debit_bound(eps)
        if low>rule.mean:
            raise ArithmeticError("debit-bounded lower estimate exceeds optimum")
        bounded=ln_fraction(low)
    info=dict(**scalar(rule),units=n,total_units=units,energy=units*log(float(r)),
              top=rule.n,mean=decimal(rule.mean),log_mean=ln_fraction(rule.mean),
              fixed=decimal(fixed),log_fixed=ln_fraction(fixed),
              extra=float(salvage),log_rescue=ln_fraction(fixed+salvage),
              log_ratio=ln_fraction(rule.mean/fixed),
              log_ratio_rescue=ln_fraction(rule.mean/(fixed+salvage)),
              log_first_gap=ln_fraction(gap),log_first_relative=ln_fraction(gap/rule.mean),
              log_debt_upper=ln_fraction(upper),cushion_units=m,log_bounded=bounded,
              lottery=float(rule.fraction),lottery_bits=rule.fraction.denominator.bit_length(),
              all_contact=int(rule.bridge),cutoff=rule.cutoff or "",grid_aux=rule.lam.denominator,
              grid_bits=rule._d.bit_length(),lo_energy=ln_fraction(rule.anchors[0]),
              hi_energy=ln_fraction(rule.anchors[1]))
    chain=TopChain(rule.n,rule.p,k)
    f=rule.fraction
    if chain.mean(f)!=rule.mean:
        raise ArithmeticError("first-step and envelope calculations disagree")
    menus=[]
    for size in MENUS:
        f0=Q((f*size)//1,size)
        fraction=chain.mean(f0)/rule.mean
        floor=rule.menu_bound(size)
        if not floor<=fraction<=1:
            raise ArithmeticError("impossible auxiliary performance")
        menus.append(dict(ratio=rr,k=k,units=n,top=rule.n,menu=size,
                          rounded=float(f0),retained=float(fraction),floor=float(floor)))
    return info,menus


def low_rows():
    for r,k in SETTINGS:
        rule=Settled(r,k,Q(r)**2)
        a0=1/(rule.lam-1)
        first=Settled(r,k,a0+Q(1,10**7))
        if first.n!=k:
            raise ArithmeticError("could not locate first nontrivial interval")
        for label,a,b in (("initial",rule.start,a0),("first",a0,first.anchors[1])):
            for i in range(33):
                x=a+(b-a)*Q(i,32)
                obj=Settled(r,k,x)
                val=obj.first_deterministic()
                f=obj.fraction
                l,u=obj.allocation(x)
                needs=any(1<z<obj.contact for z in (l,u))
                if needs!=(val<obj.mean):
                    raise ArithmeticError("first-operation contact prediction failed")
                yield dict(ratio=r,k=k,interval=label,step=i,stock=float(x),energy=ln_fraction(x),
                           top=obj.n,contact=float(obj.contact),mean=float(obj.mean),
                           lottery=float(f),upper=float(val),relative=float(val/obj.mean),
                           needs=int(needs))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    jobs=list(product(SETTINGS,GRID))
    with ProcessPoolExecutor(args.workers) as pool:
        table(OUT/"relaxed.csv",pool.map(relaxation,jobs))
        rows,menus=zip(*pool.map(comparisons,jobs))
        table(OUT/"total.csv",rows)
        table(OUT/"menu.csv",(row for part in menus for row in part))
    table(OUT/"low.csv",low_rows())
