"""First activations and the exact first-repeat event on a static network."""
from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np

from .chain import positive
from .finite import integer


@dataclass(frozen=True,slots=True)
class Lane:
    source: int
    target: int
    delay: float
    width: float
    weight: float

    def __post_init__(self):
        integer(self.source,"source",0)
        integer(self.target,"target",0)
        if self.source==self.target:
            raise ValueError("self links are not allowed")
        for x in (self.delay,self.width,self.weight):
            positive(x)


class Front:
    """One root, fixed positive delays and independent directed Poisson lanes.

    The arrival window relative to the sender's activation is
    [delay,delay+width). Intensity per unit time is rate*weight.
    """

    def __init__(self, n: int, edges, root: int=0):
        self.n = integer(n,"sites")
        self.root = integer(root,"root",0,n-1)
        self.edges = tuple(edges)
        for e in self.edges:
            if max(e.source,e.target)>=n:
                raise ValueError("site outside map")
        if len(set((e.source,e.target) for e in self.edges))!=len(self.edges):
            raise ValueError("duplicate directed lane")
        self.sender = np.asarray([e.source for e in self.edges],dtype=int)
        self.target = np.asarray([e.target for e in self.edges],dtype=int)
        self.delay = np.array([e.delay for e in self.edges],float)
        self.width = np.array([e.width for e in self.edges],float)
        self.weight = np.array([e.weight for e in self.edges],float)
        self.nominal = self.distances(self.delay[None,:])[0]
        if not np.isfinite(self.nominal).all():
            raise ValueError("restrict to sites reachable from root")

    @classmethod
    def from_navigation(cls,nav,start,width,root=0,equal_edges=False):
        if nav.sites.max_speed:
            raise ValueError("time-varying routes require a different solver")
        positive(start,zero=True)
        edges = []
        for i in range(len(nav.sites)):
            others,times = nav.routes(i,0.)
            for j,d in zip(others,times):
                edges.append(Lane(i,int(j),float(d+start),width,
                                  1. if equal_edges else 1./len(others)))
        return cls(len(nav.sites),edges,root)

    def distances(self,lengths):
        """Batch shortest paths. Infinite cost means no offer on that lane."""
        lengths = np.asarray(lengths,float)
        if (lengths.ndim!=2 or lengths.shape[1]!=len(self.edges)
                or np.any(np.isnan(lengths)) or np.any(lengths<=0)):
            raise ValueError("expected batches of positive edge lengths")
        t = np.full((len(lengths),self.n),np.inf)
        t[:,self.root] = 0.
        # In-place relaxations are monotone and cover at least one hop per pass.
        for _ in range(self.n-1):
            prev = t.copy()
            for j,e in enumerate(self.edges):
                t[:,e.target] = np.minimum(t[:,e.target],t[:,e.source]+lengths[:,j])
            if np.array_equal(t,prev):
                break
        return t

    def critical_busy(self):
        """Max of nominal last arrival minus nominal first opening, at each site."""
        b = np.full(self.n,-np.inf)
        np.maximum.at(b,self.target,
                      self.nominal[self.sender]+self.delay+self.width-self.nominal[self.target])
        return b

    def slack(self,busy):
        b = np.broadcast_to(busy,(self.n,))
        if not np.isfinite(b).all() or np.any(b<=0):
            raise ValueError("expected one positive finite occupied time per site")
        return (self.nominal[self.sender]+self.delay+self.width
                -self.nominal[self.target]-b[self.target])

    def evaluate(self,first,last,busy):
        """Read exact first/last offsets, negative first offset for no proposal."""
        f = np.asarray(first,float)
        u = np.asarray(last,float)
        if (f.ndim!=2 or f.shape[1]!=len(self.edges) or u.shape!=f.shape
                or not np.isfinite(f).all() or not np.isfinite(u).all()):
            raise ValueError("invalid endpoint arrays")
        b = np.broadcast_to(busy,(len(f),self.n))
        if not np.isfinite(b).all() or np.any(b<=0):
            raise ValueError("invalid occupied times")
        open_edge = f>=0.
        if np.any(open_edge & ((u<f)|(u>self.width))):
            raise ValueError("first and last offers out of order")
        t = self.distances(np.where(open_edge,self.delay+f,np.inf))
        start = t[:,self.sender]
        late = (open_edge & np.isfinite(start) &
                (start+self.delay+u>=t[:,self.target]+b[:,self.target]))
        senders = np.zeros_like(t,dtype=bool)
        for j,i in enumerate(self.sender):
            senders[:,i] |= late[:,j]
        return t,senders

    def sample(self,rate,busy,n,rng):
        """Joint simulation using two exponential deviates per directed lane."""
        positive(rate)
        integer(n,"histories")
        f,q = rng.exponential(size=(2,n,len(self.edges)))/(rate*self.weight)
        # Given first f, the remaining interval is an independent Poisson process.
        # If the backward wait exceeds this interval the last offer is the first one.
        last = np.maximum(f,self.width-q)
        first = np.where(f<self.width,f,-1.)
        return self.evaluate(first,last,busy)

    def critical_factors(self,busy,tol=1e-10):
        """Per-sender limiting late probability if reverse/geodesic ratios agree.

        Conditions are checked numerically using an absolute tolerance. Refuse
        other critical geometries, including a mixture of late and early lanes.
        """
        positive(tol,zero=True)
        slack = self.slack(busy)
        if np.any(slack>tol):
            raise ValueError("positive nominal slack")
        reverse = {(e.target,e.source):e.weight for e,s in zip(self.edges,slack)
                   if abs(s)<=tol}
        parents = [(e.source,e.target) for e in self.edges
                   if abs(self.nominal[e.source]+e.delay-self.nominal[e.target])<=tol]
        if set(reverse)!=set(parents):
            raise ValueError("critical lanes must reverse exactly the shortest-path lanes")
        ratio = np.full(self.n,np.nan)
        ratio[self.root] = 0.
        for e in self.edges:
            pair = (e.source,e.target)
            if pair in reverse:
                c = reverse[pair]/e.weight
                previous = ratio[e.target]
                if math.isfinite(previous) and not math.isclose(c,previous,rel_tol=1e-12):
                    raise ValueError("nonproportional reverse intensities")
                ratio[e.target] = c
        if not np.isfinite(ratio).all():
            raise ArithmeticError("missing shortest-path predecessor")
        return ratio/(1+ratio)


def fan(k,rate,a,b,return_share=1.):
    """Exact for a star. Direct return surrogate for a dense network.

    k leaves, normalized outward weights 1/k, inward weight return_share.
    a = busy - 2*delay - width and b = width - a.
    """
    integer(k,"number of leaves")
    positive(rate)
    positive(a,zero=True)
    positive(b)
    positive(return_share)
    r = rate/k
    t = return_share*rate
    x,y = r*b,t*b
    if x+y<1e-3:
        # Integral of x exp(-x s) [1-exp(-y s)] on [0,1].
        prob = x*y*(.5-(2*x+y)/6+(3*x*x+3*x*y+y*y)/24-
                    (4*x**3+6*x*x*y+4*x*y*y+y**3)/120+
                    (5*x**4+10*x**3*y+10*x*x*y*y+5*x*y**3+y**4)/720)
    else:
        prob = (-t*math.expm1(-x)+r*math.exp(-x)*math.expm1(-y))/(r+t)
    hit = math.exp(-r*a)*prob
    if not 0<=hit<=1:
        raise ArithmeticError("return probability lost precision")
    return -math.expm1(k*math.log1p(-hit)) if hit<1 else 1.
