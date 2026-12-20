"""H1. Blind placement, density thresholds and predictive information.

All masses and loads are per position. See docs/theory/traffic.md.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import exp,expm1,isfinite,log,log1p

from scipy.optimize import brentq

from .conventions import Convention
from .finite import integer
from .records import probability


def binary_kl(p,q):
    """KL(Bernoulli(p) || Bernoulli(q)), nats."""
    probability(p)
    if not 0.<q<1.:
        raise ValueError("need a nondegenerate reference")
    if p==1.:
        return -log(q)
    if p==0.:
        return -log1p(-q)
    if abs(p-q)>min(q,1-q)/2.:
        return p*log(p/q)+(1.-p)*log((1.-p)/(1.-q))
    d = p-q
    if abs(d)<1.e-5*min(q,1-q):
        # Taylor polynomial through fourth order around equality.
        return (d*d/2.)*(1./q+1./(1.-q)+d*(1./(1.-q)**2-1./q**2)/3.
                          +d*d*(1./q**3+1./(1.-q)**3)/6.)
    return p*log1p(d/q)+(1-p)*log1p(-d/(1-q))


def floor_nats(retry,*,relax=False):
    """Infimum over arbitrary g<1, positive activation unit and g,R approaching 1.

    relax=True allows any high-group fraction in (0,1) in the operation.
    Otherwise use a single high symbol and integer d.
    """
    c = (1.-probability(retry))/2.
    if c==0:
        return 0.,.5
    if relax:
        def gradient(q):
            return log1p(c/(q*(1.-q-c)))-c/(q*(1.-q))
        # A well-conditioned interval for practical gaps.
        if c<1.e-6:
            # Below this range the stationary point is indistinguishable for the value.
            q = .5-c/3.
        else:
            q = brentq(gradient,.25,min(.5,1.-c-1.e-10))
    else:
        q = min((.5,1/3),key=lambda u:binary_kl(u+c,u))
    return binary_kl(q+c,q),q


def crossover():
    """Retry fraction where alphabets 2 and 3 give equal limiting infima."""
    gap = brentq(lambda c:binary_kl(.5+c,.5)-binary_kl(1/3+c,1/3),1/6,.5)
    return 1.-2*gap


@dataclass(frozen=True,slots=True)
class Boundary:
    density: float      # saddle position in units of K
    slope: float        # b at tangency
    load: float         # viable load at tangency


@dataclass(frozen=True,slots=True)
class Blind:
    """One uniform offer, then with probability retry one further blind offer per loser."""
    retry: float = 0.

    def __post_init__(self):
        probability(self.retry)

    @property
    def quadratic(self):
        return (1.-self.retry)/2.

    @property
    def inverse_cubic(self):
        # S^{-1}(n) = n + quadratic*n^2 + inverse_cubic*n^3 + ...
        h = self.retry
        return 1/3-h/3+h*h/2

    def attempts(self,z):
        if not isfinite(z) or z<0:
            raise ValueError("nonnegative finite viable load required")
        return z+self.retry*(z+expm1(-z))

    def cover(self,z):
        return -expm1(-self.attempts(z))

    def acceptance(self,z):
        return 1. if z==0. else self.cover(z)/z

    def derivatives(self,z):
        """dS/dz, d^2 S/dz^2."""
        e = exp(-self.attempts(z))
        d = 1.-self.retry*expm1(-z)
        return e*d,e*(self.retry*exp(-z)-d*d)

    def load(self,x):
        """Positive inverse S^{-1}(x), including zero by continuity."""
        if not 0.<=x<1.:
            raise ValueError("density must lie in [0,1)")
        y = -log1p(-x)
        if self.retry==0. or not x:
            return y
        return brentq(lambda z:self.attempts(z)-y,0.,y,xtol=1.e-16)

    def cost(self,x):
        return 1. if x==0. else self.load(x)/x

    def boundary(self,a):
        """Unique minimizer of (S^{-1}(x)/x - a)/x for 0<a<1."""
        if not 0.<a<1.:
            raise ValueError("incomplete blank return must lie in (0,1)")

        def derivative(z):
            if z==0.:
                return a-1.
            n = self.cover(z)
            return 1.-(2*z/n-a)*self.derivatives(z)[0]

        z = brentq(derivative,0.,8.,xtol=1.e-15)
        x = self.cover(z)
        b = (z/x-a)/x
        return Boundary(x,b,z)

    def roots(self,a,b,tol=2.e-13):
        """Nonzero scalar fixed points, increasing order. tol merges near tangencies."""
        if not isfinite(b) or not 0.<=b<=1. or not 0.<=tol<=.001:
            raise ValueError("invalid slope or tangent tolerance")
        edge = self.boundary(a)
        if b<edge.slope-tol:
            return ()
        if b<=edge.slope+tol:
            return (edge.density,)

        def f(z):
            if z==0:
                return 1.-a
            x = self.cover(z)
            return z/x-a-b*x

        return tuple(self.cover(z) for z in (brentq(f,0.,edge.load,xtol=1.e-15),
                                              brentq(f,edge.load,3.,xtol=1.e-15)))

    def lower_delivery(self,resource=1.):
        """Infimum g admitting a persistent state when R*visibility <= resource."""
        r = probability(resource)
        if r<=self.quadratic:
            return 1.

        def derivative(z):
            if z==0.:
                return self.quadratic-r
            x = self.cover(z)
            return (1+r*x-(z/x)*(1.+2*r*x)*self.derivatives(z)[0])/x
        # derivative near 0 is quadratic-r. Solve away from endpoints.
        if r-self.quadratic<1.e-7:
            return 1.-(r-self.quadratic)**2/(4.*self.inverse_cubic)
        z = brentq(derivative,0.,6.)
        x = self.cover(z)
        return z/(x*(1.+r*x))


def rates(rule: Convention,visibility=1.):
    if rule.local!=0 or rule.change!=0:
        raise ValueError("unreserved exact copying required")
    if not rule.base<rule.same<1. or not 0.<rule.success<1. or rule.reset<=0.:
        raise ValueError("need useful signals and a strictly subcritical blank")
    p = probability(visibility)
    a = rule.success*(1.+rule.reset*(rule.base-rule.setting))
    b = rule.success*rule.reset*(rule.same-rule.base)*p
    return a,b


def common(rule: Convention,service: Blind,current,previous,*,visibility=1.):
    """Next density when every complete pair agrees on a single setting."""
    a,b = rates(rule,visibility)
    return service.cover(probability(current)*(a+b*probability(previous)))


def thresholds(rule: Convention,service: Blind,visibility=1.):
    a,b = rates(rule,visibility)
    edge = service.boundary(a)
    roots = service.roots(a,b)
    return dict(blank=a,improvement=b,critical=edge.slope,critical_density=edge.density,
                signal=rule.base+edge.slope/(rule.success*rule.reset*visibility) if visibility else None,
                lower=roots[0] if roots else None,upper=roots[-1] if roots else None,
                info=binary_kl(rule.same,rule.base),unit=rule.unit)


def threshold_by_alphabet(d,service: Blind,unit,g,reset,visibility=1.):
    """Term of the fixed-cost minimization. Infinite symbols are a limit only."""
    d = integer(d,"alphabet",2)
    if not (0<unit<=60. and 0.<g<1. and 0.<reset<=1. and 0.<visibility<=1.):
        raise ValueError("invalid transfer conditions")
    q = 1./d
    x = 1./(1.+(d-1)*exp(-unit))
    a = g*(1.+reset*(q-x))
    if a<=0. or a>=1. or x<=q or x>=1.:
        raise ValueError("insufficient arithmetic precision")
    boundary = service.boundary(a)
    required = q+boundary.slope/(g*reset*visibility)
    return dict(d=d,setting=x,a=a,tangent=boundary.density,b=boundary.slope,p=required,
                nats=binary_kl(required,q) if required<1. else None)


def minimum(service: Blind,unit,g,reset,visibility=1.,*,limit=10000):
    """Find the best integer d. Include a lower bound on all omitted alphabets.

    A returned empty search with bound equal to infinity denotes analytic infeasibility.
    The tail certificate is in exact arithmetic, without a roundoff enclosure.
    """
    integer(limit,"search depth",2,1000000)
    threshold_by_alphabet(2,service,unit,g,reset,visibility)
    gap = service.boundary(g).slope/(g*reset*visibility)
    if gap>=1.:
        return None,1,float("inf")
    best = None
    for d in range(2,limit+1):
        row = threshold_by_alphabet(d,service,unit,g,reset,visibility)
        if row["nats"] is not None and (best is None or row["nats"]<best["nats"]):
            best = row
        q = 1./(d+1)
        if best is not None and 2*q<=1.-gap:
            bound = binary_kl(q+gap,q)
            if bound>best["nats"]:
                return best,d,bound
    raise ValueError("increase alphabet search depth or inspect near infeasibility")


def density_floor(service: Blind,density):
    """Single-high-symbol infimum in nats, requiring sustained density at least density.

    Only the limit of high delivery and small thermal unit is covered. When a
    slope of one would be needed, no choice of finite alphabet can meet it.
    """
    from math import ceil,floor
    if not 0.<=density<1.:
        raise ValueError("invalid required density")
    if density==0.:
        value,q = floor_nats(service.retry)
        return service.quadratic,value,int(round(1./q))
    slope = (service.quadratic+service.inverse_cubic*density if density<1.e-7
             else (service.cost(density)-1.)/density)
    if slope>=1.:
        return slope,None,None
    start = max(2,floor(1./(1.-slope))+1)
    end = max(start,ceil(2./(1.-slope)))
    if end>10**7:
        raise ValueError("too close to density limit for enumeration")
    value,d = min((binary_kl(1./d+slope,1./d),d) for d in range(start,end+1)
                  if 1./d+slope<1.)
    return slope,value,d


def search(service: Blind,unit,g,reset,visibility=1.,*,limit=1<<45,guard=1.e-13):
    """Branch over alphabet intervals with a KL tangent lower bound.

    The integer d at the optimum can be very large. This avoids enumerating all
    small d. The guard is for near ties in double arithmetic, not certification.
    """
    integer(limit,"search depth",4,1<<52)
    if not 0.<=guard<.001:
        raise ValueError("invalid pruning allowance")
    records = {}
    best = None

    def probe(d):
        nonlocal best
        if d not in records:
            t = threshold_by_alphabet(d,service,unit,g,reset,visibility)
            if t["nats"] is not None and (best is None or
                    (t["nats"],d)<(best["nats"],best["d"])):
                best = t
            records[d] = t
        return records[d]

    probe(2)
    gap = service.boundary(g).slope/(g*reset*visibility)
    if gap>=1.:
        return None,0,None,len(records)
    intervals = []
    d = 2
    while True:
        q = 1./(d+1)
        if best and 2*q<=1.-gap:
            bound = binary_kl(q+gap,q)
            if bound>best["nats"]+guard:
                break
        nxt = min(2*d,limit)
        if nxt==d:
            raise ValueError("increase search depth")
        probe(nxt)
        intervals.append((d,nxt))
        d = nxt

    def tangent(t,u):
        # Linear support plane at t, evaluated at u.
        p,q = t["p"],1./t["d"]
        return (t["nats"]+(u["p"]-p)*log(p*(1.-q)/(q*(1.-p)))
                +(1./u["d"]-q)*(q-p)/(q*(1.-q)))

    while intervals:
        lo,hi = intervals.pop()
        if hi-lo<2:
            continue
        x,y = probe(lo),probe(hi)
        if x["p"]>=1. and y["p"]>=1.:
            continue
        lower = max(min(row["nats"],tangent(row,other)) for row,other in ((x,y),(y,x))
                    if row["nats"] is not None)
        if lower>best["nats"]+guard:
            continue
        mid = (lo+hi)//2
        probe(mid)
        intervals.extend([(lo,mid),(mid,hi)])
    return best,d,bound,len(records)
