"""D2h. Integrate local orientation information near a symmetric sampling frequency."""
from __future__ import annotations

from math import comb, factorial, pi, sqrt
from itertools import product

import numpy as np
from scipy.special import roots_hermitenorm,roots_legendre

from .common import table
from .epoch_paths import OUT
from .orientation import mmse,rule,spectrum
from .skew import half_log


def coefficients(n):
    """Coefficients of E exp(-x Lambda) through degree n around zero."""
    moments = [1]
    out = [1.]
    for k in range(1,n+1):
        v = sum((-1)**(i+1)*comb(2*k,2*i)*moments[k-i] for i in range(1,k+1))
        moments.append(v)
        lam = sum(comb(k,j)*moments[j] for j in range(k+1))
        out.append((-1)**k*lam/(2**k*factorial(k)))
    return np.array(out)


COEFF = coefficients(12)


def effective(x,order=24):
    x = np.asarray(x,dtype=float)
    p = mmse(x,order=order)
    raw = (1-(1+x)*p)/(1-x*p)
    below = x<.005
    u = np.where(below,x,0.)
    # Keep the cancellation in 1-(1+x)Psi algebraic through x^2.
    numerator = -u**3*np.polynomial.polynomial.polyval(u,COEFF[3:]+COEFF[2:-1])
    stable = np.where(below,numerator/(1-u*np.polynomial.polynomial.polyval(u,COEFF)),raw)
    return stable, raw


def explicit_scores(x):
    """Direct Gaussian integration of the centered, nuisance-adjusted score."""
    t = sqrt(x)
    z,w = roots_legendre(512)
    # Integrate the two components over the standard noise in [-12, 12].
    y = np.r_[t+12*z,-t+12*z]
    c = 6*w*np.exp(-72*z*z)/sqrt(2*pi)
    wt = np.r_[c,c]
    u = np.tanh(t*y)
    v = y-t*u
    lam = np.sum(wt*u*v)/np.sum(wt*v*v)
    return np.sum(wt*(u-lam*v)**2)


def checks():
    for x in (1.e-4,.00025,.001,.004,.005,.01,.05,.25,1.,2.,4.,10.,25.,100.):
        a,b = effective(x)
        c = explicit_scores(x)
        yield dict(x=x,info=float(a),projected=c,raw=float(b),absolute=abs(a-c),
                   relative=abs(a/c-1),relative_raw=abs(b/c-1),
                   small_ratio=a/((2/3)*x**3),loss_linear=(1-x*mmse(x)))


def small_gaps():
    z,w = roots_hermitenorm(256)
    weight = w/sqrt(2*pi)
    for a,i in product((.2,.6,-.4),range(8)):
        t = 2.**-i
        # Positive orientation, two possible ages.
        mean = second = third = 0.
        for sign in (-1,1):
            y = z+t*(sign-a)
            r = np.tanh(half_log(y,t,a))
            p = .5*(1+sign*a)
            mean += p*np.sum(weight*r)
            second += p*np.sum(weight*r**2)
            third += p*np.sum(weight*abs(r)**3)
        th = (2/3)*a*a*(1-a*a)**2*t**6
        yield dict(imbalance=a,t=t,first=mean,second=second,absolute_third=third,
                   prediction=th,ratio=second/th,normalized_third=third/t**9,
                   symmetry_residual=abs(mean-second))


def coefficient(order=32):
    l,w = spectrum(order)
    return float(w @ (l**-.5))


def leading(a,s):
    eta = (2/3)*a*a*(1-a*a)**2
    return (1+a)**2*s**1.5*coefficient()/(3*sqrt(eta))


def local(delta,s,order=24):
    if delta==0:
        return .5
    y,w = rule(order,-9,4)
    x = y*y
    value = effective(x,order=order)[0]
    return 2/sqrt(pi)*s**1.5*np.dot(w*x*np.exp(-s*x),mmse(delta*delta*value,order=order))


def curves():
    for s,delta in product((.125,1.),(0.,.5,1.,2.,4.,8.,16.,32.,64.,256.,1024.)):
        x = local(delta,s,order=48)
        val = s**1.5*coefficient()/sqrt(6)
        y = local(delta,s,order=24)
        yield dict(noise=s,delta=delta,risk=x,scaled=delta*x,asymptote=val,
                   relative_error=abs(y/x-1))


if __name__=="__main__":
    table(OUT/"scores.csv",checks())
    table(OUT/"gap.csv",small_gaps())
    table(OUT/"asymmetry.csv",curves())
    for a,s in product((.4,-.4),(.125,1.)):
        print(a,s,leading(a,s))
