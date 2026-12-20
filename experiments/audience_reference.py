"""H2 reference implementation. Explicit placements and tiny exhaustive laws.

These small tests never call the fast count or placement engines.
"""
from __future__ import annotations

from collections import defaultdict
from itertools import permutations,product
from math import comb,prod

import numpy as np


def seats(K,open,count,prob):
    """One offer to each of count tickets with probability prob.

    An offer is uniform among all K sites, irrespective of open.
    """
    p = np.array([1.])
    for _ in range(count):
        win = prob*(open-np.arange(len(p)))/K
        p = np.r_[p*(1-win),0.]+np.r_[0.,p*win]
        p = p[:open+1]
    return enumerate(p)


def tiny(m,K,current,previous):
    """Exhaust a single step, retaining the joint law of all ticket and winner totals.

    Uniform order of old marks includes redundant permutations of copies.
    Average over erasures separately at each site. Uniform winning subsets
    conditional on the count follow by exchangeability of the blind offers.
    """
    if not 2<=K<=6 or sum(current)>5:
        raise ValueError("use only tiny systems")
    old = np.repeat([*range(m.k),-1],[*previous,K-sum(previous)])
    seen = np.repeat(np.arange(m.k),current)
    D = m.rule.delivered()
    access = m.access
    pmarks = sorted(set(permutations(old)))
    q = defaultdict(float)
    for perm in pmarks:
        laws = []
        for i,j in zip(seen,perm):
            v = 0. if j<0 else access[i,j]
            laws.append(v*D[0,0]+(1-v)*D[0,-1])
        for z in product(range(3),repeat=len(seen)):
            prob = prod(a[b] for a,b in zip(laws,z))/len(pmarks)
            ticket = tuple(sum(v for v,l in zip(z,seen) if l==i) for i in range(m.k))
            q[ticket] += prob
    p = defaultdict(float)
    for ticket,mass in q.items():
        total = sum(ticket)
        for x in product(*(range(z+1) for z in ticket)):
            n = sum(x)
            pr = prod(comb(z,j) for j,z in zip(x,ticket))/comb(total,n)
            for first,q1 in seats(K,K,total,1.):
                for second,q2 in seats(K,K-first,total-first,m.service.retry):
                    if first+second==n:
                        p[total,first,*x] += mass*pr*q1*q2
    return dict(p)


def explicit(rng,m,K,x0,m0,T):
    """Literal site assignments. Draw the increment, blank, reset and delivery.

    Equal offsets permit coding the true increment as zero for a correct
    transmission. Draw an independent continuous priority for tied tickets.
    Return old-site records, active counts, flags and two rounds of placements.
    """
    p = m.rule
    def random_order(counts):
        return rng.permutation(np.repeat(np.arange(-1,m.k),[K-sum(counts),*counts]))
    users,old = random_order(x0),random_order(m0)
    matrix = m.access
    result = []
    for step in range(1,T+1):
        active = np.flatnonzero(users>=0)
        here,there = users[active],old[active]
        visible = (there>=0)&(rng.random(len(here))<matrix[here,there])
        delta = np.where(rng.random(len(here))<p.same,0,rng.integers(1,p.d,len(here)))
        blank = rng.integers(p.d,size=len(here))
        high = np.where(visible,delta,blank)==0
        refresh = rng.random(len(here))<p.reset
        new = rng.random(len(here))<p.setting
        tries = 1+refresh*(high.astype(int)-new)
        pool = np.repeat(here,tries)
        pool = pool[rng.random(len(pool))<p.success]
        out = np.full(K,-1)
        def draw(tickets):
            targets = rng.integers(K,size=len(tickets))
            priority = rng.random(len(tickets))
            ok = np.zeros(len(tickets),dtype=bool)
            for j in np.argsort(priority):
                if out[targets[j]]<0:
                    out[targets[j]] = tickets[j]
                    ok[j] = True
            return ok
        ok = draw(pool)
        again = pool[(~ok)&(rng.random(len(pool))<m.service.retry)]
        extra = draw(again)
        result.append(dict(time=step,previous=(old>=0).sum(),current=len(here),
                           within=(visible&(here==there)).sum(),across=(visible&(here!=there)).sum(),
                           viable=len(pool),first=ok.sum(),retries=len(again),second=extra.sum(),
                           winners=(out>=0).sum(),counts=np.bincount(out[out>=0],minlength=m.k)))
        old,users = users,out
    return result
