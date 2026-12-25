"""Fast radial ordering and finite reception for the one-shot problem.

Time in units of the common spare a, distance in units of c*a. Input positions
are in radial order. A direction tree avoids building all O(n²) possible edges.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.spatial import cKDTree


@dataclass(frozen=True)
class Trials:
    early: np.ndarray
    heard: np.ndarray      # reports used (zero for blind trials)
    extended: np.ndarray   # remove range constraint, keep times


class Sites:
    def __init__(self, radius, direction):
        r = np.asarray(radius, dtype=float)
        d = np.asarray(direction, dtype=float)
        if (r.ndim != 1 or d.shape != (len(r), 3) or not len(r)
                or (np.diff(r) < 0).any() or not np.isfinite(r).all() or r[0] <= 0
                or not np.allclose(np.linalg.norm(d, axis=1), 1., atol=1.e-13, rtol=0)):
            raise ValueError("need sorted positive radii and unit directions in R³")
        self.r = r
        self.d = d
        self.tree = cKDTree(d)

    def run(self, reach=np.inf, gains=None):
        """Pair range is reach*gains[i]*gains[j], reciprocal and preassigned.

        On a single pass, apply each early trial to *all* useful receivers,
        including those closer to the origin. Earlier (inner) stations can
        change their report count but never their timing. Count the reach-free
        counterfactual on the same pass, with no change in trial roles.
        """
        if not (reach >= 0):
            raise ValueError("invalid reach")
        r, d = self.r, self.d
        n = len(r)
        if gains is not None:
            gains = np.asarray(gains, float)
            if gains.shape != (n,) or not np.isfinite(gains).all() or min(gains) <= 0:
                raise ValueError("require finite positive site gains")
        early = np.zeros(n, bool)
        visible = np.zeros(n, np.int32)
        long = np.zeros_like(visible)
        for i in range(n):
            if visible[i]:
                continue
            early[i] = True
            s = r[i]
            # At s <= 1/2 the cap is the whole sphere, otherwise widens
            # with receiver radius. A tiny pad is only for the tree lookup.
            cap = 2. if s <= .5 else np.sqrt((2*(r[-1]-s)+1)/(r[-1]*s))
            ix = np.asarray(self.tree.query_ball_point(d[i], cap+1.e-11,
                                                       return_sorted=False))
            ix = ix[(r[ix] >= s-.5) & (ix != i)]
            u = d[ix]-d[i]
            term = (s*r[ix])*np.einsum("ij,ij->i", u, u)
            dr = r[ix]-s
            use = term <= 2*dr+1
            target = ix[use]
            long[target] += 1
            if np.isfinite(reach):
                limit = reach if gains is None else reach*gains[i]*gains[target]
                target = target[term[use]+np.square(dr[use]) <= np.square(limit)]
            visible[target] += 1
        if not np.array_equal(early, visible == 0) or (long < visible).any():
            raise ArithmeticError("profile violates local timing rule")
        long[early] = 0
        return Trials(early, visible, long)
