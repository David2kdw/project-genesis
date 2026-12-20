"""H3. Directed assignment, counterfactual masks and shuffles.

Roles are ordered pairs (writer, reader) using -1 for an absent circuit.
Each complete row is a distinct inherited origin, even for duplicate offsets.
Partial rows have no uninterrupted complete origin. No further acquisitions.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from .conventions import Convention
from .finite import integer
from .traffic import Blind,rates
from .records import probability


def fractions(x,k):
    a = np.asarray(x,dtype=float)
    if a.shape!=(k,) or not np.isfinite(a).all() or (a<0.).any() or a.sum()>1.+1.e-12:
        raise ValueError("invalid fractions")
    return a


@dataclass(frozen=True,slots=True)
class Users:
    rule: Convention
    roles: tuple[tuple[int,int],...]
    plain: float | None = None
    service: Blind = Blind()

    def __post_init__(self):
        rates(self.rule)
        if self.plain is None:
            object.__setattr__(self,"plain",self.rule.success)
        if probability(self.plain)<=0. or not isinstance(self.service,Blind):
            raise ValueError("invalid ticket service")
        integer(len(self.roles),"carrier classes",1,2048)
        v = tuple((integer(i,"writer",-1,self.rule.d-1),integer(j,"reader",-1,self.rule.d-1))
                  for i,j in self.roles)
        object.__setattr__(self,"roles",v)

    @property
    def k(self):
        return len(self.roles)

    def matrix(self,V):
        a = np.asarray(V,dtype=float)
        if (a.shape!=(self.k,self.k) or not np.isfinite(a).all() or
                (a<0.).any() or (a>1.).any()):
            raise ValueError("invalid access matrix")
        return np.ascontiguousarray(a)

    def policy(self,name,groups=None):
        """Origin-specific masks act only on interactions of two complete carriers.

        'blank' erases all marks, including those from partial origins.
        'masked' erases every transmission between complete origins, self included.
        'compatible' protects all recipients from reading a nonmatching mark.
        Matrix entries not facing both a reader and writer are irrelevant.
        """
        w,r = np.asarray(self.roles).T
        j = (w>=0)&(r>=0)
        pair = j[:,None]&j[None,:]
        if name=="open":
            return np.ones((self.k,self.k))
        if name=="blank":
            return np.zeros((self.k,self.k))
        if name=="own":
            use = np.eye(self.k,dtype=bool)
        elif name=="across":
            use = ~np.eye(self.k,dtype=bool)
        elif name=="group":
            ids = np.asarray(groups)
            if ids.shape!=(self.k,) or ids.dtype.kind not in "iu":
                raise ValueError("group label required for every class")
            use = ids[None,:]==ids[:,None]
        elif name=="masked":
            use = False
        elif name=="compatible":
            return (r[:,None]==w[None,:]).astype(float)
        else:
            raise ValueError("unknown masking policy")
        return (~pair|use).astype(float)

    def effective(self,V):
        """Unit full-mark improvement, allowing harm and missing circuits."""
        w,r = np.asarray(self.roles).T
        x = np.where(r[:,None]==w[None,:],1.,-1/(self.rule.d-1))
        valid = (r[:,None]>=0)&(w[None,:]>=0)
        return self.matrix(V)*x*valid

    def groups(self):
        """Exchangeability group for the post-filter shuffle. Ignore nonreaders."""
        w,r = np.asarray(self.roles).T
        if self.plain==self.rule.success:
            return r
        return np.where(r<0,-1,r+(w<0)*self.rule.d)

    def loads(self,current,previous,V,shuffle=False):
        """Conditional expected viable ticket counts divided by capacity."""
        x,y = (fractions(u,self.k) for u in (current,previous))
        w,r = np.asarray(self.roles).T
        p = self.rule
        signal = self.effective(V)@y
        g = np.where(w<0,self.plain,p.success)
        v = g*(1.+(r>=0)*p.reset*(p.base-p.setting+(p.same-p.base)*signal))
        if shuffle:
            groups = self.groups()
            for t in np.unique(groups[groups>=0]):
                ind = groups==t
                if x[ind].sum()>0.:
                    v[ind] = x[ind]@v[ind]/x[ind].sum()
        return x*v

    def step(self,current,previous,V,shuffle=False):
        z = self.loads(current,previous,V,shuffle)
        return z*self.service.acceptance(z.sum())

    def path(self,current,previous,V,T,shuffle=False):
        x,y = (fractions(u,self.k) for u in (current,previous))
        out = np.empty((integer(T,"steps",1)+2,self.k))
        out[0:2] = y,x
        for j in range(T):
            out[j+2] = self.step(out[j+1],out[j],V,shuffle)
        return out


def potential(B,p,q):
    """Effective transmission e, quadratic term Q, and delayed potential G."""
    z = np.asarray(B,dtype=float)
    if (z.ndim!=2 or z.shape[0]!=z.shape[1] or not np.array_equal(z,z.T) or
            not np.isfinite(z).all() or z.min()<0. or z.max()>1.):
        raise ValueError("symmetric nonnegative access matrix required")
    p,q = (fractions(x,len(z)) for x in (p,q))
    if min(p.sum(),q.sum())<1-1.e-12:
        raise ValueError("use shares within the active population")
    Q = p@z@p
    return p@z@q,Q,Q-.5*np.abs(p-q).sum()**2
