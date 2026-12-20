"""H2d. Independent balanced panels and one-update marginal laws."""
from __future__ import annotations

from dataclasses import replace
from math import exp,pi,sqrt

import numpy as np

from .audience import Audience
from .finite import integer
from .records import probability


def coefficients(m: Audience):
    """Numerators in the proposed likelihood expansions of docs/theory/panels.md."""
    c = m.constants()
    r,k,b,d = m.rule,m.k,m.b,m.delta
    n,L,a = c["N"],c["load"],c["A"]
    M = (k-1)*(k-2)/k**3
    v = c["Vc"]
    b2 = 2*r.success**2*r.reset*(1-r.setting)*(r.same-r.base)
    nu = m.second(m.visibility*n)-a
    G = 2*a**3-3*nu*a+3*(n/k)**2*d*d*b*(2*b*a-b2)
    return dict(B0=(d*b*n/k)**2*(k-1),
                B1=(d*b)**2*n**3*(k-1)*(L/k-v)/(k*L**2),
                G=G,H0=8*(d*b)**3*n**2*M,H1=4*(d*b)**3*n**5*M*G/L**3,
                H12=8*(d*b)**5*n**6*M/(k*L)**2,A2=b*d*(k-1)*c["D"])


def design(m: Audience,opposite,obs,T):
    """Return power and information constant C for a single short history."""
    integer(T,"observation length",1,3)
    if obs not in ("ticket","people") or not isinstance(opposite,bool) or not m.delta:
        raise ValueError("specify a nonzero contrast and observation type")
    if opposite:
        replace(m,delta=-m.delta)
    c = coefficients(m)
    I = m.constants()["J_"+obs]**2
    if T==3:
        return 1,(4 if opposite else 1)*I*c["A2"]**2
    if opposite:
        return 5,I**3*(c["H0"]**2+(c["H1"]**2+3*c["H12"]**2)*(T==2))/6
    return 2,I**2*(c["B0"]**2+c["B1"]**2*(T==2))/2


def tv_constant(m: Audience,opposite,obs):
    """Leading TV coefficient at the first date only."""
    J = m.constants()["J_"+obs]
    c = coefficients(m)
    if opposite:
        replace(m,delta=-m.delta)
        return abs(c["H0"])*J**3*(1+4*exp(-1.5))/(6*sqrt(2*pi))
    return c["B0"]*J**2*exp(-.5)/sqrt(2*pi)


def match_rooks(per,k):
    """Count size-j matchings in k disjoint complete per-by-per bipartite blocks.

    The answer is the k-th power of the single-block matching polynomial.
    """
    integer(per,"per label",1)
    integer(k,"labels",2)
    a = [1]
    for j in range(1,per+1):
        a.append(a[-1]*(per+1-j)**2//j)
    v = [1]
    # Coefficient recurrence from a*v'=k*a'*v. No floating point here.
    for j in range(1,per*k+1):
        s = sum(((k+1)*i-j)*a[i]*v[j-i] for i in range(1,min(per,j)+1))
        value,extra = divmod(s,j)
        if extra:
            raise ArithmeticError("nonintegral matching count")
        v.append(value)
    return v


def weights(K,A,k):
    """Balanced coefficient of (delta*D/2)^j in the finite probability formula.

    Both dates have A users. Use integer counts until final floating division.
    """
    integer(K,"capacity",k,4096)
    integer(k,"labels",2,32)
    integer(A,"balanced count",k,K)
    if A%k:
        raise ValueError("label imbalance")
    v = match_rooks(A//k,k)
    f = 1
    for j in range(1,A+1):
        f *= k*j
        v[j] *= f
    out = []
    denom = 1
    for t in range(A+1):
        if v[0]<0:
            raise ArithmeticError("contraction must be a squared norm")
        out.append((v[0]<<t)/denom)
        for j in range(A-t):
            v[j] = v[j+1]-(A-j-t)**2*v[j]
        denom *= (K-t)*(t+1)*k
    return np.array(out,dtype=np.longdouble)


def ticket_parts(m: Audience,K,A=None):
    """PMF for zero preference, plus even and odd corrections for +/- delta.

    Evaluate the neutral polynomials by their order-two recurrence. Horner
    assembly avoids subtraction of almost coincident full distributions.
    """
    if A is None:
        A = int(m.initial(K).sum())
    scale = weights(K,A,m.k)
    v = m.rule.delivered().astype(np.longdouble)
    q = v[0,-1]
    q = q/q.sum()
    use = v[0,0]
    D = use/use.sum()-q
    r = q+m.visibility*D
    w = K-A
    base = np.ones(1,dtype=np.longdouble)
    prev = None
    extra = np.zeros((2,2*A+1),dtype=np.longdouble)
    slope = D*m.delta/2
    rqr = np.convolve(r,q-r)
    for u in range(A+1):
        l = A-u
        if u>0:
            for j in range(2):
                extra[j,:2*u+1] = np.convolve(extra[j,:2*u-1],slope)
        if l:
            extra[l%2,:2*u+1] += scale[l]*base
        if u==A:
            break
        first = np.convolve((w-u)*q+(2*u+1)*r,base)
        if u:
            first += (np.longdouble(u)*u/(u+w))*np.convolve(rqr,prev)
        prev,base = base,first/(w+u+1)
    return np.vstack((base,extra))


def seated_parts(parts,K,retry):
    """Apply the exact two-round occupancy law in O(K^2) operations.

    Condition first on viable total z and first hits f. Then z-f failed
    tickets each independently add a hit with probability retry*(1-t/K),
    where t is current total hits. Backward accumulation over remaining
    attempts applies this transition to all mixtures at the same time.
    """
    probability(retry)
    data = np.asarray(parts,dtype=np.longdouble)
    integer(K,"capacity",1,4096)
    if (data.ndim!=2 or data.shape[1]<1 or data.shape[1]>2*K+1 or
            not np.isfinite(data).all()):
        raise ValueError("invalid ticket data")
    width = data.shape[1]
    z = np.arange(K+1)
    new = 1-z.astype(np.longdouble)/K
    F = np.zeros((width,K+1),dtype=np.longdouble)
    F[0,0] = 1.
    for j in range(1,width):
        F[j] = F[j-1]*(1-new)
        F[j,1:] += F[j-1,:-1]*new[:-1]
    if retry==0.:
        return data@F
    p = np.zeros((len(data),K+1),dtype=np.longdouble)
    more = retry*new
    for left in reversed(range(width)):
        f = z[:width-left]
        p[:,:len(f)] += data[:,left+f]*F[left+f,f]
        if left:
            gain = p*more
            p -= gain
            p[:,1:] += gain[:,:-1]
    return p


def information(parts,opposite):
    """TV and symmetric quadratic separation sum (p-q)^2/[(p+q)/2]."""
    base,even,odd = parts
    mass = base+even+odd
    reference = base+even-odd if opposite else base
    delta = 2*odd if opposite else even+odd
    if (not np.isfinite(parts).all() or min(reference.min(),mass.min())< -1.e-20 or
            abs(mass.sum()-1.)>1.e-13 or abs(reference.sum()-1.)>1.e-13):
        raise ArithmeticError("check PMF conditioning or precision")
    q = .5*(mass+reference)
    good = q>0.
    return dict(tv=float(np.abs(delta).sum()/2),quad=float((delta[good]**2/q[good]).sum()),
                mass_error=float(max(abs(mass.sum()-1.),abs(reference.sum()-1.))),
                negative=float(-np.minimum(0.,np.minimum(reference,mass)).sum()))
