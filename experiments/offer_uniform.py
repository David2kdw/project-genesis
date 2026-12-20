"""F5c. Quantitative weighted margin at the critical retention, including mu=0."""
from itertools import product

from .common import table
from .offer_forecast import PATH
from .offer_proof import D, LOWER, Q, R, R0, U, UPPER, Y, coefficients, signs


def certificate():
    for xp, xm in product([1, -1], repeat=2):
        for label, expr in signs(xp, xm):
            for slope in (LOWER, UPPER):
                scaled = expr.subs({R: R0 + slope*U, D: 1})
                c = coefficients(scaled, [U, Y], [8, 10])
                ratios = []
                for (i, j), value in c.items():
                    # At these degrees the Bernstein coordinates of the affine
                    # comparator 50 mu + Pr{w=r} are its grid-point values.
                    weight = Q(i, 8) + Q((1+xp)*j + (1+xm)*(10-j), 20)
                    if weight:
                        ratios.append(value/weight)
                    elif value < 0:
                        raise ArithmeticError((xp, xm, label, slope, i, j))
                if min(ratios) <= 0:
                    raise ArithmeticError("margin failed")
                yield dict(x_plus=xp, x_minus=xm, endpoint=label, slope=str(slope),
                           count=len(c), positive=len(ratios),
                           ratio=str(min(ratios)), bound=float(min(ratios)))


if __name__ == "__main__":
    table(PATH/"weighted_margin.csv", certificate())
