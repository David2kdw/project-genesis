"""Effects of a single extra candidate edge under a fixed Poisson budget."""
from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import comb

from .dilution import S,_negative_exp
from .finite import integer


def change_at_zero(du,dv,au,av):
    """First- and second-order coefficients of expected ordered-pair change.

    du,dv are existing degrees. au,av sum inverse degrees of existing neighbors.
    """
    first = int(du==0)+int(dv==0)
    second = Fraction(-2,(du+1)*(dv+1))
    for d,a in ((du,au),(dv,av)):
        if d:
            second += (Fraction(1,2)+2*a)/(d*(d+1))
        else:
            second += Fraction(1,2)
    return first,second


def path_leaf(half_length,t=Fraction(1,4)):
    """Exact ordered-pair change from joining an isolate to a path midpoint.

    t = exp(-m/6) is rational, path has 2*half_length+1 vertices.
    """
    h = integer(half_length,"half length")
    if not isinstance(t,Fraction) or not 0<t<1:
        raise ValueError("t must be a rational between 0 and 1")
    p,q,r = 1-t**3,1-t**2,1-t**6
    a = (1-p**h)/(1-p)
    incoming = p*a+p**(h-1)*(r-p)
    return -2*(1+incoming)*(p-q)*a+q*(1+2*incoming)+r*(1+2*q*a)


def _mul(a,b):
    """Multiply nonnegative interval enclosures in fixed point."""
    return a[0]*b[0]//S,(a[1]*b[1]+S-1)//S


def _powers(m,d,n):
    unit = _negative_exp(Fraction(m,d))
    out = [(S,S)]
    for _ in range(n):
        out.append(_mul(out[-1],unit))
    return out


def _inside(k,l,m,degree):
    """One clique of k vertices. l of them see the extra gateway.

    Returns intervals on all ordered pairs, vertices reaching the gateway and
    vertices reachable from it. degree is the gateway's budget divisor.
    """
    sizes = (1,l,k-l)
    gate = _powers(m,degree,l)
    side = _powers(m,k,l*(k+1))
    bulk = _powers(m,k-1,k*k)
    def empty(u,z):
        return _mul(gate[u[0]*z[1]],
                    _mul(side[u[1]*sum(z)],bulk[u[2]*(z[1]+z[2])]))
    def factor(v,u):
        return comb(v[1],u[1])*comb(v[2],u[2])
    def difference(v,u):
        return tuple(a-b for a,b in zip(v,u))
    def subsets(v):
        return product(*(range(a+1) for a in v))
    def restrict(bounds,max_count):
        lo,hi = max(0,bounds[0]),min(max_count*S,bounds[1])
        if hi<lo:
            raise ArithmeticError("negative width from subset recursion")
        return lo,hi

    mass = {}
    totals = [[0,0] for _ in range(3)]
    for v in subsets(sizes):
        n = sum(v)
        if not n:
            continue
        value = [[n*S,n*S],[v[0]*S,v[0]*S]]
        for u in subsets(v):
            if u==v or not sum(u):
                continue
            w = factor(v,u)
            q = empty(u,difference(v,u))
            for j in range(2):
                a,b = _mul(mass[u][j],q)
                value[j][0] -= w*b
                value[j][1] -= w*a
        all_roots = restrict(value[0],n)
        gate_root = restrict(value[1],v[0])
        mass[v] = all_roots,gate_root
        weight = factor(sizes,v)
        q = empty(v,difference(sizes,v))
        for total,interval,amount in zip(totals,(all_roots,all_roots,gate_root),(n,v[0],n)):
            lo,hi = _mul(interval,q)
            total[0] += weight*lo*amount
            total[1] += weight*hi*amount
    return [restrict(x,limit) for x,limit in zip(totals,((k+1)**2,k+1,k+1))]


def merger(k,l,m):
    """Exact outward bounds on W(after)-W(before) for two mirrored dense groups."""
    k = integer(k,"clique size",2,64)
    l = integer(l,"satellites",1,min(k,4))
    if not isinstance(m,(int,Fraction)) or m<=0:
        raise ValueError("positive exact budget required")
    old,past,_ = _inside(k,l,m,l)
    new,incoming,outgoing = _inside(k,l,m,l+1)
    # Access to the gateway is independent of its outbound intensities.
    if past[1]<incoming[0] or incoming[1]<past[0]:
        raise ArithmeticError("inconsistent incoming counts")
    a,b = _negative_exp(Fraction(m,l+1))
    cross = _mul(_mul(incoming,outgoing),(S-b,S-a))
    return (Fraction(2*(new[0]+cross[0]-old[1]),S),
            Fraction(2*(new[1]+cross[1]-old[0]),S))
