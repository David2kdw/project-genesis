"""After a lesson, a locally usable opportunity arrives. T70–71."""
from fractions import Fraction as F

from .schools import reachable


def solve(a, b):
    """Fraction-free elimination on a small integer system."""
    mat = [list(row)+[v] for row, v in zip(a, b, strict=True)]
    d = len(mat)
    prev = 1
    for j in range(d-1):
        step = mat[j][j]
        if step == 0:  # not expected for a discounted transition matrix
            raise ArithmeticError("zero pivot")
        for u in range(j+1, d):
            for k in range(j+1, d+1):
                mat[u][k], rem = divmod(step*mat[u][k]-mat[u][j]*mat[j][k], prev)
                if rem:
                    raise ArithmeticError("non-exact elimination")
            mat[u][j] = 0
        prev = step
    v = [F()] * d
    for j in reversed(range(d)):
        v[j] = (mat[j][-1] - sum(mat[j][k]*v[k] for k in range(j+1, d))) / F(mat[j][j])
    return v


def weights(n, g, common):
    if not 0 < g < 1:
        raise ValueError("g must be strictly between zero and one")
    a = g.numerator
    b = g.denominator-a
    if common:
        return [b]+[0]*((1 << n)-2)+[a]
    return [a**x.bit_count()*b**(n-x.bit_count()) for x in range(1 << n)]


def optimal(graph: tuple[int, ...], g: F, *, common=False, forecast=False) -> F:
    """Exact long-run average fraction via a renewal at full spontaneous success.

    Rewards are collected at the current state, then a transition occurs.
    The all-weather event is the stop, even when other events can lead to
    the all-live state. No truncation of the waiting-time distribution.
    """
    n = len(graph)
    if not 1 <= n <= 4:
        raise ValueError("meant for small graphs")
    w = weights(n, g, common)
    den = sum(w)
    states = range(len(w))
    sky = tuple(i for i in range(len(w)-1) if w[i])
    subsets = [tuple(sorted(reachable(graph, live))) for live in states]

    def policy(v):
        # Rank states by their value, breaking ties by target mask.
        if not forecast:
            expected = [sum(w[r]*v[m | r] for r in sky) for m in states]
        p = []
        for options in subsets:
            row = [0]*len(w)
            if forecast:
                for r in sky:
                    m = max(options, key=lambda t: v[t | r])
                    row[m | r] += w[r]
            else:
                m = max(options, key=lambda t: expected[t])
                for r in sky:
                    row[m | r] += w[r]
            p.append(row)
        return p

    selected = policy([i.bit_count() for i in states])
    while True:
        v = solve([[den*(i == j)-selected[i][j] for j in states] for i in states],
                  [den*i.bit_count() for i in states])
        greedy = policy(v)
        if selected == greedy:
            return v[-1]*w[-1]/(den*n)
        selected = greedy


def floor_rate(qs, g):
    """Last entry in qs persists. This is (414), deliberately separate."""
    n = qs[0]
    return (qs[-1] + g*sum((1-g)**j*(x-qs[-1]) for j, x in enumerate(qs))) / n


def cap_rate(qs, g):
    return min(((1-g)*F(x, qs[0])+j*g)/(1-g+j*g) for j, x in enumerate(qs))


def square(s: int, length: int):
    """Compute (419) from the ages of a column, including age zero."""
    if s < 2 or length < 1:
        raise ValueError
    g = F(1, s)
    col = g + sum((1-g)**age*g*F(length+1-age, s+length)
                  for age in range(1, length+1))
    return col, F(length+1, s+length)


def ladder(s: int, length: int):
    """Sum (428) by layer. Rounding leaves one short block in some layers."""
    if s < 2 or length < 0:
        raise ValueError
    g = F(1, s)
    a = b = g
    width = 1
    yield width, a, b
    for _ in range(length):
        width = (s*width+s-2)//(s-1)
        a = g*width + a
        b = g*width + (1-g)*b
        yield width, a, b


def crossings(bits, alternating: bool):
    """Local progress when the active branches of one wave meet, T71.

    Rows compare neighbours. The wrap-around switch goes straight through.
    """
    y = list(bits)
    h = len(y)
    if not h or h % 2 or any(x not in (0, 1) for x in y):
        raise ValueError("positive even width and binary state required")
    m = h*(h-1)//2
    for i in range(2*m):
        start = i % 2 if alternating else int(i >= m)
        for j in range(start, h-1, 2):
            if y[j+1] > y[j]:
                y[j+1], y[j] = y[j], y[j+1]
    return tuple(y)
