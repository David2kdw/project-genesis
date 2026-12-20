"""I2. Equal-prior testing bounds after the histories start to differ."""
from __future__ import annotations

from math import comb

from .common import table
from .moving_proof import sqrt
from .provision_proof import Box, SCALE, ceil, num
from .zero_visits import CASES, OUT, certify, void


def cells(V, dates):
    """Exchangeable count law by inclusion-exclusion."""
    for k in range(dates+1):
        p = sum((-1)**j * comb(k, j) * V[dates-k+j] for j in range(k+1))
        if not 0 < p.lo <= p.hi < SCALE:
            raise ArithmeticError("count atom did not certify interior")
        yield p*comb(dates, k)


def power(a, n):
    ans = num(1)
    if n < 0:
        raise ValueError("negative histories")
    while n:
        if n % 2:
            ans *= a
        n //= 2
        a *= a
    return ans


def crossing(rho, level):
    """First positive integer n with rho**n <= level, certified."""
    t = num(level)
    if not (0 < rho.lo <= rho.hi < SCALE and t.lo == t.hi and 0 < t.lo < SCALE):
        raise ValueError("invalid affinity or cutoff")

    def below(n):
        p = power(rho, n)
        if p.hi <= t.lo:
            return True
        if p.lo > t.hi:
            return False
        raise ArithmeticError("uncertain threshold")

    lo, hi = 0, 1
    while not below(hi):
        lo, hi = hi, hi*2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if below(mid):
            hi = mid
        else:
            lo = mid
    return hi


def absolute(v):
    if v.hi < 0:
        return -v
    if v.lo > 0:
        return v
    return Box(0, max(v.hi, -v.lo))


def resolution(limit=22):
    for m in CASES:
        _, models = certify(m)
        left, right = ([void(z, i) for i in range(limit+1)] for z in models.values())
        for n in range(m+1, limit+1):
            A, B = (list(cells(seq, n)) for seq in (left, right))
            for row in A, B:
                total = sum(row)
                if not total.lo <= SCALE <= total.hi:
                    raise ArithmeticError("count mass")
            tv = sum(absolute(a-b) for a, b in zip(A, B))/2
            rho = sum(sqrt(a*b) for a, b in zip(A, B))
            if n == m+1:
                expected = absolute(left[n]-right[n])*2**m
                if tv.hi < expected.lo or expected.hi < tv.lo:
                    raise ArithmeticError("first separation identity")
            low, high = crossing(rho, ".6"), crossing(rho, ".2")
            row = dict(equal_through=m, visits=n, necessary90=low, sufficient90=high,
                       denominator=10**24)
            for key, z in (("tv",tv), ("one_minus_affinity",1-rho)):
                row[key+"_lo"] = z.lo*row["denominator"]//SCALE
                row[key+"_hi"] = ceil(z.hi*row["denominator"], SCALE)
            yield row


if __name__ == "__main__":
    table(OUT/"separation.csv", resolution())
