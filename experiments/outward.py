"""Positive normal integrals with integer endpoints. All arguments are exact integers.

Returned bounds use the common fixed-point denominator S. Only nonnegative
arguments up to the stated ranges are needed for the finite archive check.
"""
from fractions import Fraction
from math import isqrt

S = 10**40


def up(a,b):
    return -((-a)//b)


def pi_bounds():
    def atan(n):
        a = sum(Fraction((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(36))
        return a,a+Fraction(1,73*n**73)
    a,b = atan(5)
    c,d = atan(239)
    return int(S*(16*a-4*d)),int(S*(16*b-4*c))+1


PI_LOW,PI_HIGH = pi_bounds()


def root(a,b):
    if a<0 or b<=0:
        raise ValueError("square root domain")
    low = isqrt(S*S*a//b)
    return low,low+1


R,RR = root(S,2*PI_HIGH)[0],root(S,2*PI_LOW)[1]


def decay(a,b):
    """Enclose exp(-a/b) by series at a/(64b) and six outward squarings."""
    if b<=0 or not 0<=a<=64*b:
        raise ValueError("exponent magnitude must lie in [0,64]")
    l = h = total_lo = total_hi = S
    for i in range(1,37):
        d = (64*i)*b
        l,h = l*a//d,up(h*a,d)
        if i%2:
            total_lo -= h
            total_hi -= l
        else:
            if i!=36:
                total_lo += l
            total_hi += h
    if total_lo<=0:
        raise ArithmeticError("reduction failed")
    for _ in range(6):
        total_lo = total_lo*total_lo//S
        total_hi = up(total_hi*total_hi,S)
    return total_lo,min(S,total_hi)


def gaussian(a,b):
    """Normal density and upper tail at sqrt(a/b), including the origin."""
    if a<0 or b<=0:
        raise ValueError("invalid squared argument")
    if a>=81*b:
        # At 9, e^-40.5 / sqrt(2 pi) < 1e-17 and Q <= phi/9.
        return 0,S//10**17,0,S//10**17
    d,e = decay(a,2*b)
    pl,ph = d*R//S,up(e*RR,S)
    if a==0:
        return pl,ph,S//2,S//2
    x,y = root(a,b)
    # Integral from zero equals x phi(x) sum_{k>=0} x^(2k)/(2k+1)!!.
    l = h = vl = vh = S
    for k in range(1,320):
        div = (2*k+1)*b
        l,h = l*a//div,up(h*a,div)
        vl += l
        vh += h
        if h<=S//10**24 and 2*a<=div:
            vh += h
            break
    else:
        raise ArithmeticError("positive series did not converge")
    lo = S//2-up(y*ph*vh,S*S)
    hi = S//2-(x*pl*vl//(S*S))
    return pl,ph,max(0,lo),min(S//2,hi)


def power(x,n,high=False):
    """Bound (x/S)^n in one direction, 0 <= x <= S."""
    if not (0<=x<=S and isinstance(n,int) and n>=0):
        raise ValueError("bad positive power")
    offset = S-1 if high else 0
    prod = S
    while n:
        if n%2:
            prod = (prod*x+offset)//S
        x = (x*x+offset)//S
        n //= 2
    return prod


assert up(decay(81,2)[1]*RR,S)<S//10**17
