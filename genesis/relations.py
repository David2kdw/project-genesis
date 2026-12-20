"""Analog records of differences between sites, without a surviving absolute zero.

The matrices here are for small networks and exact conditional experiments.
A row of the incidence matrix is -1 at the tail and +1 at the head. Linear
readers must recover the requested contrast for *every* static field.
"""
from __future__ import annotations

from numbers import Integral
import numpy as np


def incidence(n: int, edges) -> np.ndarray:
    """Return the oriented edge-by-site matrix. Repeated edges are distinct records."""
    if not isinstance(n, Integral) or isinstance(n, bool) or n < 2:
        raise ValueError("at least two sites")
    pairs = list(edges)
    a = np.asarray(pairs)
    if not pairs or a.shape != (len(pairs), 2) or a.dtype.kind not in "iu":
        raise ValueError("expected a nonempty list of integer pairs")
    if a.min() < 0 or a.max() >= n or np.any(a[:, 0] == a[:, 1]):
        raise ValueError("invalid edge")
    b = np.zeros((len(a), n))
    b[np.arange(len(a)), a[:, 0]] = -1.
    b[np.arange(len(a)), a[:, 1]] = 1.
    return b


def contrast(n: int, source: int, target: int) -> np.ndarray:
    return incidence(n, [(source, target)])[0]


def variance(flow: np.ndarray, cov: np.ndarray):
    """Quadratic form on the last axis, including batches of flows and covariance matrices."""
    return np.einsum("...i,...ij,...j->...", flow, cov, flow)


def _covariance(a, n):
    a = np.asarray(a, dtype=float)
    if a.shape != (n, n) or not np.isfinite(a).all() or not np.allclose(
            a, a.T, atol=1.e-12, rtol=1.e-12):
        raise ValueError("expected a finite symmetric covariance matrix")
    if np.linalg.eigvalsh(a)[0] < -1.e-12*max(1., abs(a).max()):
        raise ValueError("covariance is not positive semidefinite")
    return (a+a.T)/2.


class Relations:
    """One connected network and a specified contrast, with a common noise variance.

    The variance of drift between times t and s is |t-s| times the site covariance
    for the Brownian model. The optimum for fixed ages is among linear estimators
    unbiased for arbitrary initial site values. Contrast weights may depend on ages
    if these are observed. No hidden prior on between-site levels is used.
    """

    def __init__(self, n: int, edges, source=0, target=1, *, noise=0.125, drift=None):
        b = incidence(n, edges)
        z = contrast(n, source, target)
        if not np.isfinite(noise) or noise <= 0:
            raise ValueError("positive instrument variance required")
        k = np.eye(n) if drift is None else _covariance(drift, n)
        # Drop one column to remove the arbitrary origin. Exclude disconnected
        # networks here. Choose the connected component explicitly at the call site.
        a = b[:, 1:]
        if np.linalg.matrix_rank(a) != n-1:
            raise ValueError("pass a connected graph containing source and target")
        self.b = b
        self.z = z
        self.noise = float(noise)
        self.edge_cov = b @ k @ b.T
        self.endpoint = float(z @ k @ z)
        self.static = a @ np.linalg.solve(a.T @ a, z[1:])
        self.resistance = float(self.static @ self.static)
        self.cycles = np.linalg.qr(a, mode="complete")[0][:, n-1:]

    def covariance(self, ages) -> np.ndarray:
        """Conditional error covariance of the stored differences, with Brownian drift."""
        t = np.asarray(ages, dtype=float)
        if t.shape[-1:] != (len(self.b),) or not np.isfinite(t).all() or np.any(t < 0):
            raise ValueError("provide one nonnegative age per edge")
        joint = np.minimum(t[..., :, None], t[..., None, :])
        return self.edge_cov * joint + self.noise * np.eye(len(self.b))

    def average(self, increment_mean, half_between) -> np.ndarray:
        """Average covariance for untagged records with iid ages.

        For separable stationary increments of variance F(distance in time) K,
        supply E F(T) and E F(|T-T'|)/2. Use zero for the latter for one shared
        age. F(t)=t for Brownian drift. Requires an independent sampling design.
        """
        if (not np.isfinite([increment_mean, half_between]).all()
                or not 0 <= half_between <= increment_mean):
            raise ValueError("expected 0 <= half_between <= increment_mean")
        return (increment_mean-half_between)*self.edge_cov + np.diag(
            self.noise + half_between*np.diag(self.edge_cov))

    def _solve(self, cov):
        c, f = self.cycles, self.static
        if c.shape[1] == 0:
            return np.broadcast_to(f, cov.shape[:-1])
        rhs = c.T @ (cov @ f[..., None])
        adjust = np.linalg.solve(c.T @ cov @ c, rhs)
        return f - (c @ adjust)[..., 0]

    def tagged(self, ages) -> tuple[np.ndarray, np.ndarray]:
        """Optimal conditional weights and risk, assuming exact age tags."""
        cov = self.covariance(ages)
        f = self._solve(cov)
        return f, variance(f, cov)

    def untagged(self, increment_mean, half_between) -> tuple[np.ndarray, float]:
        """Optimal fixed weights and expected risk, given the timing design."""
        cov = self.average(increment_mean, half_between)
        f = self._solve(cov)
        return f, float(variance(f, cov))


    def binary_covariance(self, confidence) -> np.ndarray:
        """Posterior contrast covariance for independent ages 0 or 1.

        confidence is 2 P(old | report) - 1 for each record. The ages must be
        independent conditional on all reports, which are independent of the
        field and noise given ages. Confidence zero is a completely missing
        report under the fair prior. Network weights use the reported values.
        """
        h = np.asarray(confidence, dtype=float)
        if h.shape[-1:] != (len(self.b),) or not np.isfinite(h).all() or np.any(abs(h)>1):
            raise ValueError("provide one signed confidence in [-1,1] per edge")
        p = .5*(1+h)
        joint = p[..., :, None]*p[..., None, :]
        i = np.arange(len(self.b))
        joint[...,i,i] = p
        return self.edge_cov*joint + self.noise*np.eye(len(self.b))

    def binary(self, confidence) -> tuple[np.ndarray, np.ndarray]:
        """Optimal conditional weights and risk given independent binary age reports."""
        cov = self.binary_covariance(confidence)
        f = self._solve(cov)
        return f, variance(f, cov)
