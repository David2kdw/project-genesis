"""Very small H3 laws by direct enumeration of positions and recipients."""
from __future__ import annotations

from collections import defaultdict
from itertools import product,permutations
from math import prod,comb

from .audience_reference import seats


def law(m,pair,old):
    w,r = pair
    p = m.rule
    g = p.success if w>=0 else m.plain
    if r<0:
        return 1-g,g,0.
    high = p.base if old<0 else p.same if r==old else (1-p.same)/(p.d-1)
    gain = p.reset*high*(1.-p.setting)
    cost = p.reset*(1.-high)*p.setting
    mid = 1.-gain-cost
    return cost+mid*(1-g)+gain*(1-g)**2,mid*g+2*gain*g*(1-g),gain*g*g


def exhaust(m,K,x,w,V,shuffle):
    if not 1<=K<=6 or sum(x)>4 or max(sum(w),sum(x))>K:
        raise ValueError("small enumerations only")
    def expand(z):
        return tuple(i for i,a in enumerate(z) for _ in range(a))
    recipients = expand(x)
    slots = expand(w)+(-1,)*(K-sum(w))
    old = sorted(set(permutations(slots)))
    def group(j):
        u,r = m.roles[j]
        return r,m.rule.success if u>=0 else m.plain
    swap = [recipients]
    if shuffle:
        swap = sorted({p for p in permutations(recipients)
                       if all(group(i)==group(j) for i,j in zip(recipients,p))})
    base = defaultdict(float)
    for seq in old:
        pairs = []
        for i,j in zip(recipients,seq):
            if j<0 or m.roles[i][1]<0 or m.roles[j][0]<0:
                pairs.append([(-1,1.)])
            else:
                pairs.append([(m.roles[j][0],V[i,j]),(-1,1.-V[i,j])])
        for mark in product(*pairs):
            chance = prod(p for _,p in mark)/(len(old)*len(swap))
            if not chance:
                continue
            for assignment in swap:
                # Leave every gated signal at its original position.
                classes = tuple(sorted((i,h) for i,(h,_) in zip(assignment,mark)))
                base[classes] += chance
    pool = defaultdict(float)
    for kinds,prob in base.items():
        laws = [law(m,m.roles[i],h) for i,h in kinds]
        for values in product(range(3),repeat=len(recipients)):
            p = prob*prod(v[j] for j,v in zip(values,laws))
            z = [0]*m.k
            for (i,_),v in zip(kinds,values):
                z[i] += v
            pool[tuple(z)] += p
    ans = defaultdict(float)
    for z,p in pool.items():
        total = sum(z)
        hits = defaultdict(float)
        for f,u in seats(K,K,total,1.):
            for a,g in seats(K,K-f,total-f,m.service.retry):
                hits[f+a] += u*g
        for y in product(*(range(v+1) for v in z)):
            q = prod(comb(i,j) for i,j in zip(z,y))/comb(total,sum(y))
            ans[total,*y] += p*q*hits[sum(y)]
    return {y:p for y,p in ans.items() if p>0.}
