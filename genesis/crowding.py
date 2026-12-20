"""G4. Time-dependent allocation while the initial bare stock declines.

The two switches split a comparison law into changes to the opportunity
for a first assembly and to the subsequent growth of complete lineages.
Only the joint and the empty choices correspond to the two full services.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import expm1,log
import numpy as np
from scipy.integrate import trapezoid

from .assembly import Scheme
from .finite import integer
from .passage import moments
from .recovery import Retention


@dataclass(frozen=True)
class Background:
    p: Scheme
    stock: np.ndarray         # [round, bare/K, writer/H, reader/H] (3 values)
    availability: np.ndarray  # per pooled ticket, from census j to census j+1
    arrivals: np.ndarray      # [round, route, first mark], before sign matching
    future: np.ndarray        # upper bounds on remaining arrivals by route
    retain: float = 1.

    @property
    def depth(self):
        return len(self.availability)


def background(p: Scheme, depth=720, *, compete=True, retain=1.):
    """Initial stock and acquisition volume. Ignore any later J -> single spillover."""
    T = integer(depth,"last arrival",1,100000)
    if type(compete) is not bool:
        raise ValueError("boolean service switch required")
    law = Retention(p,retain)
    g_w,A = law.single_rates
    S = np.zeros((T+1,3))
    S[0,0] = 1.
    q = np.ones(T)
    a = np.zeros((T+1,3,2))
    g,w,v,l = p.success,p.writer,p.reader,p.local
    m = p.simultaneous*w*v+p.linked
    home = l*p.keep
    r = retain*(1.-p.tickets(False)[0,0])
    for j in range(T):
        U,W,R = S[j]
        load = (1.-l)*g*U/(1.-l*g*U)
        if compete and load>0:
            q[j] = -expm1(-load)/load
        single = l+(1.-l)*q[j]
        ap = A-(1.-q[j])*(A-l*r)
        u = g*single*U
        S[j+1] = u,g_w*single*W+w*u,ap*R+v*u
        a[j+1,0,0] = m*u
        a[j+1,1,0] = w*ap*R
        a[j+1,2,0] = v*g_w*(single-home)*W
        a[j+1,2,1] = v*g_w*home*W
    U,W,R = S[-1]
    fresh = g*U/(1.-g)
    bound = np.array([m*fresh,w*A/(1.-A)*(R+v*fresh),v*g_w/(1.-g_w)*(W+w*fresh)])
    if not (np.isfinite(S).all() and np.min(a)>=-1.e-12 and np.isfinite(bound).all()):
        raise ArithmeticError("invalid immigration process")
    return Background(p,S,q,a,bound,retain)


def clearance_survival(p: Scheme, clear, retain=1.):
    """Survival with a constant acceptance probability for each pooled child."""
    if not 0.<=clear<=1.:
        raise ValueError("invalid service")
    b = Retention(p,retain).pair
    if clear==0 or b==0.:
        return np.zeros(2)
    law = p.tickets(True)
    r0,r1 = b*(1.-law[:2,0])
    t0,t1 = b*law[:2,2]
    l = p.local
    gap = r0*clear*(1.-l+l*t1)-(1-l*r1)*(1.-clear*t0)
    z = max(0.,gap)/(clear*((1-l*r1)*t0+l*r0*t1))
    x = r0*z/(1-clear*t0*(1-z))
    return np.array([x,r1*z+clear*t1*x*(1.-z)])/b


@dataclass(frozen=True)
class Forecast:
    """Opportunity schedule and potentially different service for complete carriers."""
    arrivals: Background
    family: Background

    def __post_init__(self):
        a,b = self.arrivals,self.family
        if a.p!=b.p or a.depth!=b.depth or a.retain!=b.retain:
            raise ValueError("incompatible growth parameters")
        self.law.perron()

    @property
    def law(self):
        return Retention(self.p,self.arrivals.retain)

    def coefficients(self):
        """Recurrences propagate b(1-psi), where b includes both circuit retentions."""
        b = self.law.pair
        raw = self.p.tickets(True)
        return b*(1.-raw[:2,0]),b*raw[:2,2]

    @property
    def p(self):
        return self.arrivals.p

    @property
    def T(self):
        return self.arrivals.depth

    @property
    def opportunities(self):
        return self.arrivals.arrivals/self.p.d

    @property
    def q(self):
        return self.family.availability

    def survival_bounds(self):
        """Backward recursion with all subsequent service bounded by constants."""
        p = self.p
        z = np.zeros((2,self.T+1,2))
        b = self.law.pair
        z[0,-1] = b*clearance_survival(p,self.q[-1],self.law.keep)
        z[1,-1] = b*self.law.survival()
        r,t = self.coefficients()
        for j in range(self.T-1,-1,-1):
            a = self.q[j]*z[:,j+1,:1]
            x = (1-p.local)*a+p.local*z[:,j+1,1:]
            z[:,j] = r*x+t*a*(1-x)
        return z/b

    def rates(self):
        rates = np.einsum("tji,kti->kj",self.opportunities,self.survival_bounds())
        rates[1] += self.arrivals.future/self.p.d
        return rates

    def budget(self):
        """Bound E|error| from omitted arrivals and using free service after T."""
        p = self.p
        rho,_,h = self.law.perron()
        tail = self.arrivals.future.sum()/p.d*h.max()*rho**(-self.T-1)
        # 1-q <= load/2 <= (1-lambda)*gamma^(j+1)/(2(1-lambda*gamma)).
        missed = (1.-p.local)*p.success**(self.T+1)/(2*(1-p.local*p.success)*(1-p.success))
        return tail+missed*moments(p,self.law.keep)[1]

    def amplitudes(self):
        """First two cumulants, free service after T, arrivals only through T."""
        p = self.p
        rho,_,h = self.law.perron()
        m,q = h.copy(),moments(p,self.law.keep)[0]
        a = self.opportunities
        total = np.zeros((2,3))
        r,t = self.coefficients()
        for j in range(self.T,0,-1):
            total[0] += (a[j]@m)*rho**(-j)
            total[1] += (a[j]@q)*rho**(-2*j)
            valid = self.q[j-1]
            mixed = (1-p.local)*valid*m[0]+p.local*m[1]
            sq = (1-p.local)*valid*q[0]+p.local*q[1]
            q = (r*sq+t*valid*(q[0]+2*self.law.pair*m[0]*mixed))/rho**2
            m = (r*mixed+t*valid*m[0])/rho
        return total

    def transforms(self,axis):
        """Log-argument Laplace integrands used for relative sizes."""
        p = self.p
        rho,_,h = self.law.perron()
        z = np.asarray(axis,dtype=float)
        if z.ndim!=1 or not len(z) or not np.isfinite(z).all() or z.min() < -110. or z.max()>120.:
            raise ValueError("invalid real grid")
        last = max(self.T,int(np.ceil((z.max()+35.)/log(rho))))
        if last>250000:
            raise ValueError("growth too slow")
        data = np.zeros((2,3,len(z)))
        data[:,0] = data[:,1] = self.law.pair*h[:,None]*np.exp(z-last*log(rho))
        result = np.zeros((3,3,len(z)))
        p0 = self.opportunities/self.law.pair
        (r0,r1),(t0,t1) = self.coefficients()
        for j in range(last,0,-1):
            if j<=self.T:
                result += p0[j,:,:1,None]*data[0]+p0[j,:,1:,None]*data[1]
            if j==1:
                break
            c = self.q[j-1] if j<=self.T else 1.
            f = c*data[0]
            mix = (1.-p.local)*f+p.local*data[1]
            u,v,w = f
            x,y,d = mix
            f[2] = w*(1.-x)-u*d+2.*v*y
            f[1] = v*(1.-x)-u*y
            f[0] = u*(1.-x)
            data[0] = r0*mix+t0*f
            data[1] = r1*mix+t1*f
        if not np.isfinite(result).all() or result.min()<-1.e-9:
            raise ArithmeticError("invalid Laplace transform")
        return result

    def shares(self,step=.15,low=29.,high=64.):
        if not .002<=step<=1 or not 4.<=low<=110 or not 4.<=high<=120:
            raise ValueError("invalid real integral")
        x = np.arange(-low,high,step)
        terms = self.transforms(x)
        u,v,w = terms.sum(axis=0)
        phi = np.exp(-u)
        mass = trapezoid(terms[:,1]*phi,x=x,axis=1)
        same = trapezoid(phi*w,x=x)
        different = trapezoid(phi*v**2,x=x)
        paired = trapezoid(phi*w**2,x=x)/6
        return dict(share_simultaneous=mass[0],share_reader=mass[1],share_writer=mass[2],
                    one_pair=same,distinct=different,repeated=paired,
                    route_total=mass.sum(),partition_total=same+different)


def services(rule,depth=720,*,retain=1.):
    full = background(rule,depth,compete=False,retain=retain)
    with_loss = background(rule,depth,compete=True,retain=retain)
    return {"matched":Forecast(full,full),"assembly":Forecast(with_loss,full),
            "family":Forecast(full,with_loss),"collision":Forecast(with_loss,with_loss)}
