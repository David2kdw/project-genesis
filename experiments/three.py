"""D2l. Deterministic finite lower, upper, lower certificate. No floating input."""
from __future__ import annotations

from math import comb
from pathlib import Path

from .common import table
from .outward import S,PI_LOW,PI_HIGH,up,decay,gaussian,power,root

OUT = Path("results/rare")
# Thresholds and response heights in hundredths. The centering pilot uses 64 traces.
CUTS = tuple(range(160,551,10))
LEVELS = tuple([63,104,127,141,152]+[v-39 for v in CUTS[5:-1]]+[510])
N = 4096-64
DEN = 2048


def small():
    # Fresh probability 1/sqrt(8). With no fresh observations even a known
    # origin leaves the full change variance.
    return 2*power(S-root(1,8)[1],4)


def large(step=1000):
    # p=2^-30, m=2^40, sd^2=1/8. Integrate d^2 exactly over each interval.
    z = 2**30
    total = 0
    for k in range(1,3*step//2+1):
        a = decay(k*k,4*step**2)[0]
        b = decay(8*k*k,step**2)[0]
        err = up(S*S,4*z*(z-1)*b)
        aff = power(max(0,S-err),2**41)
        total += (k**3-(k-1)**3)*a*aff
    return root(S,PI_HIGH)[0]*total//(3*step**3*S*S)


def shortfall(offset,step):
    # Ensemble CDF of threshold minus the fresh maximum, at threshold+offset/step.
    _,_,ql,qh = gaussian(8*offset*offset,step*step)
    low,high = (ql,qh) if offset<0 else (S-qh,S-ql)
    return S-power(S-low//512,N,True),S-power(S-up(high,512),N)


def points(step):
    # More negative offsets give negligible mass. Positive ones past +2
    # have nonpositive expected contribution, including a possible atom at +infinity.
    first = shortfall(-3*step,step)
    prev = first
    mass = []
    for j in range(-3*step+1,2*step+1):
        here = shortfall(j,step)
        mass.append((max(0,here[0]-prev[1]),here[1]-prev[0]))
        prev = here
    return first[1],mass


def normal_terms(index,step,num,sd_lo):
    den = step*step*num
    pl,_,ql,qh = gaussian(index*index*DEN,den)
    return (qh if index>=0 else S-ql),2*sd_lo*pl//S


def old(r,t,a,num):
    # Conditional positive-part bound times the union bound over old records.
    var_old = r*r+260
    corr = max(0,r*(64-r)-4)
    pl,ph,ql,qh = gaussian(t*t*DEN,100**2*var_old)
    pos = root(2*num*S,DEN*PI_LOW)[1]
    shift = root(4*corr*corr,var_old*DEN)[1]
    return up(N*511*((a*(S//100)+pos)*qh+shift*ph),512*S)


def upper_r(r,step,data):
    # r is the number of fresh pilot values.
    left,mass = data
    num = (64-r)**2+4
    sd = root(num,DEN)[0]
    start = (CUTS[0]*step//100)-3*step
    stop = (CUTS[-1]*step//100)+2*step
    kernel = [normal_terms(i,step,num,sd) for i in range(start,stop+1)]
    bound = up(S*num,DEN)
    for t,previous,value in zip(CUTS,(0,)+LEVELS[:-1],LEVELS,strict=True):
        a = previous+value
        delta = value-previous
        assert t*2>=a-400 and delta>=0
        base = (t-CUTS[0])*step//100
        # G(z)=A Q(z/sd)-2 sd phi(z/sd) has a minimum at A/2.
        # x=100 G, with x<=a at the left tail.
        total = a*left*S
        h,b = kernel[base]
        last = a*h-100*b
        for i,(lo,hi) in enumerate(mass):
            h,b = kernel[base+i+1]
            cur = a*h-100*b
            peak = max(last,cur)
            total += peak*(hi if peak>=0 else lo)
            last = cur
        piece = up(total,100*S)+old(r,t,a,num)
        bound += up(2*delta*piece,100)
    return bound


def middle(step=1000,tail=6):
    if step%10 or step<10 or not 1<=tail<=64:
        raise ValueError("align threshold and offset lattices")
    data = points(step)
    remaining = 512**64
    bound = 0
    for r in range(tail):
        mass = comb(64,r)*511**(64-r)
        bound += mass*upper_r(r,step,data)
        remaining -= mass
    # |signed step difference| <= 5.10, V variance <= 2+1/512
    assert max(LEVELS)<=510
    bound += 57*remaining*S
    return up(bound,512**64)


def certificate(step=1000):
    a,b,c = small(),middle(step),large(step)
    if not b<min(a,c):
        raise ArithmeticError("bounds did not separate")
    for m,d,value in ((4,"lower",a),(4096,"upper",b),(2**40,"lower",c)):
        yield dict(m=m,direction=d,numerator=value,denominator=S,mesh_per_unit=step)


if __name__=="__main__":
    table(OUT/"certificate.csv",certificate())
