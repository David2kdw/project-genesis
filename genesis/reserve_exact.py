"""Integer benchmark for a full finite store. Net steps +1 with p and -k otherwise."""
from __future__ import annotations

from fractions import Fraction
from math import lcm,log

import numpy as np

from .finite import integer


class Ladder:
    """Absorb on negative stock, including the last attempted operation in the time."""

    def __init__(self,capacity:int,p,loss:int=3):
        self.capacity = integer(capacity,"nonnegative capacity",0)
        self.loss = integer(loss,"loss size")
        self.p = Fraction(p)
        if not 0<self.p<1:
            raise ValueError("a real chance of both net outcomes is required")

    def reward(self,payments):
        """Solve (I-Q)f=g exactly with a common-denominator integer recurrence."""
        n = self.capacity+1
        if len(payments)!=n:
            raise ValueError("one running payment per stock level required")
        a,b = self.p.numerator,self.p.denominator
        g = [Fraction(x) for x in payments]
        denom = lcm(*(x.denominator for x in g))
        # delta_j = (d_j*delta_0 - c_j/denom)/a^j, delta_{n}=0.
        d,c = [1],[0]
        power = 1
        history_d = history_c = 0
        k = self.loss
        cutoff = a**k if k<n else 0
        for j,v in enumerate(g):
            history_d = a*history_d+d[j]
            history_c = a*history_c+c[j]
            if j>=k:
                history_d -= cutoff*d[j-k]
                history_c -= cutoff*c[j-k]
            d.append((b-a)*history_d)
            num = v.numerator*(denom//v.denominator)
            c.append((b-a)*history_c+b*power*num)
            power *= a
        out = []
        val = 0
        den = denom*d[n]
        for j in range(n):
            val = a*val+d[j]*c[n]-c[j]*d[n]
            out.append(Fraction(val,den))
            den *= a
        return out

    def full_mean(self):
        """Expected duration from a full reserve."""
        return self.full_reward()

    def full_reward(self,payments=None):
        """Integer payments, only f(H). O(n) steps with O(loss) working integers."""
        n = self.capacity+1
        if payments is not None and len(payments)!=n:
            raise ValueError("one integer payment per stock level required")
        a,b = self.p.numerator,self.p.denominator
        # Accumulate a^j times the sum of the previous coefficients.
        size = min(self.loss,n)
        dp,cp = [0]*size,[0]*size
        d,c = 1,0
        total_d = total_c = window_d = window_c = 0
        cutoff = a**size
        power = 1
        for j in range(n):
            total_d,total_c = a*total_d+d,a*total_c+c
            i = j%size
            window_d = a*window_d+d-cutoff*dp[i]
            window_c = a*window_c+c-cutoff*cp[i]
            dp[i],cp[i] = d,c
            amount = 1 if payments is None else integer(payments[j],"reward",0)
            d,c = (b-a)*window_d,(b-a)*window_c+b*power*amount
            power *= a
        return Fraction(total_d*c-total_c*d,(power//a)*d)

    def moments(self):
        mean = self.reward([1]*(self.capacity+1))
        second = self.reward([2*v-1 for v in mean])
        return mean,second

    def transition(self):
        n = self.capacity+1
        if n>2048:
            raise ValueError("use a sparse recurrence for large stock grids")
        q = np.zeros((n,n))
        for i in range(n):
            q[i,min(n-1,i+1)] += float(self.p)
            if i>=self.loss:
                q[i,i-self.loss] += float(1-self.p)
        return q

    def sampled(self,rng,n):
        size = integer(n,"simulations")
        active = np.arange(size)
        stock = np.full(size,self.capacity,dtype=np.int64)
        times = np.zeros(size,dtype=np.int64)
        # No censoring. Use only for modest mean lifetimes.
        while len(active):
            times[active] += 1
            stock = np.minimum(self.capacity,stock+np.where(
                rng.random(len(active))<float(self.p),1,-self.loss))
            keep = stock>=0
            stock,active = stock[keep],active[keep]
        return times


def ln_fraction(v:Fraction):
    if v<=0:
        raise ValueError("expected a strictly positive rational")
    return log(v.numerator)-log(v.denominator)
