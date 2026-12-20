"""Two-operation lower bound on the feedback advantage over stationary work kernels."""
from __future__ import annotations

from fractions import Fraction as Q
from itertools import product

from genesis.settled import Settled

from .common import table
from .control import OUT


def separation(obj):
    if not obj.cap>1/(obj.lam-1):
        return Q(0),0,None
    q=1-obj.p
    w=obj.slope/obj.ratio**obj.n/obj.lam
    y0=(obj.lam-1)*obj.cap
    def f(y):
        return obj.value(y,envelope=True)
    intercept=q*f(y0)-w*y0
    knots=[Q(1)]+[obj.level(i) for i in range(obj.n+1)]
    if any(q*f(x)>w*x+intercept for x in knots):
        raise ArithmeticError("invalid resource support")
    # Coordinates x (remaining stock) and y (high-branch target).
    # The low target is lam*x-y. Only vertex intersections are required.
    vertices=set()
    for x in (obj.start,obj.cap):
        vertices.add((x,x))
        for a in knots:
            vertices.update(((x,a),(x,obj.lam*x-a)))
    for a in knots:
        vertices.add((a,a))
        z=a/(obj.lam-1)
        vertices.add((z,z))
        for b in knots:
            vertices.add(((a+b)/obj.lam,a))
    coefficient=w/2
    at=None
    count=0
    for x,y in sorted(vertices):
        z=obj.lam*x-y
        if not (obj.start<=x<=obj.cap and 1<=y<=obj.cap and 1<=z<=obj.cap):
            continue
        count+=1
        value=1+obj.p*f(y)+q*f(z)
        gap=(w*x+intercept-q*value+w*max(0,y-x)/2)/(x-1)
        if gap<coefficient:
            coefficient=gap
            at=x,y
    if coefficient<=0:
        raise ArithmeticError("two-operation proof failed")
    return coefficient*(y0-1),count,at


def cases():
    for r,n in product(("6/5","4/3","3/2"),range(4)):
        obj=Settled(r,3,Q(r)**(n+3))
        gap,nodes,where=separation(obj)
        yield dict(ratio=r,units=n,stock=float(obj.cap),threshold=float(1/(obj.lam-1)),
                   top=obj.n,vertices=nodes,stock_min=float(where[0]) if where else "",
                   high_min=float(where[1]) if where else "",guarantee=float(gap),
                   exact_lower=str(gap),relative=float(gap/obj.mean),
                   upper_fixed_random=float(obj.mean-gap),optimal=float(obj.mean))


if __name__=="__main__":
    table(OUT/"feedback.csv",cases())
