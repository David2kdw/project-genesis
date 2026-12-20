"""Optional finite-error quadratic projection for F5d. No lifetime calibration."""
from __future__ import annotations

from dataclasses import dataclass
from math import sqrt

import numpy as np

from .conventions import Binary, moments
from .exchange import Competition
from .offers import Score
from .offer_time import Critical, gap


@dataclass(frozen=True)
class Projected:
    law: Competition
    benefit: float
    ratio: float
    odd_left: np.ndarray
    odd_right: np.ndarray
    even_right: np.ndarray
    even_weight: np.ndarray

    def amplitudes(self, census):
        """Input units are counts / sqrt(K)."""
        a = np.sum(self.even_weight*census)
        d = self.odd_left@moments(census)[4:]/self.ratio
        if a < abs(d):
            raise ValueError("census outside the adjusted nonnegative sector")
        return .5*(a+d), .5*(a-d)


def project(model: Critical, scale):
    rule = model.rule
    score = Score.given(rule)
    op = Binary.given(rule)
    g = gap(rule)
    v = op.nu
    m,l = op.pool
    even = moments(model.mix)[:4]
    _,t,d,f = even
    pool = m+l*t
    q = ((1-g)/v-op.a)/op.b
    right = np.array([1.,1/v,q,q/v])
    matrix = op.odd(np.zeros(4))
    # The last component of the dual equation is redundant.
    system = (matrix-(1-g)*np.eye(4)).T
    system[-1] = right
    left = np.linalg.solve(system,[0.,0.,0.,1.])
    if max(np.linalg.norm(matrix@right-(1-g)*right),
           np.linalg.norm(left@matrix-(1-g)*left))>2.e-14:
        raise ArithmeticError("odd projection failed")
    signal = (1-op.h)-op.j*q
    benefit = signal*(score.alpha+v*score.delta)*(m+l*q)/score.linear(even)
    odd_term = np.array([-.5*v*pool*(m+l*q),-.5*pool*(m+l*q),
                         v*v*signal*(m*d+l*f),signal*pool])
    loss = -left@odd_term
    if not (0 < loss < model.loss and benefit>0 and 0 < scale < np.inf):
        raise ValueError("outside the projected quadratic sector")
    ratio = sqrt((model.loss-loss)/benefit)
    law = Competition(model.loss,model.loss-loss,model.variance,g*scale)
    return Projected(law,benefit,ratio,left,right,even,model.weights)
