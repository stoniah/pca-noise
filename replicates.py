"""Residual sphericity and noise overlap. See replicates.md and small-samples.md.

Input matrices have n rows and k independent replicate columns.
Batches use an extra leading dimension. Dense reference code for modest n.
"""
from math import sqrt

import numpy as np

from overlap import ResidualOverlap
from tradeoff import adaptive_overlap


class ReplicateNoise:
    """The basis and choice to subtract a common mean must be prespecified."""

    def __init__(self, basis, k, *, zero_mean=False):
        if not isinstance(k, (int, np.integer)) or k < (2 if zero_mean else 4):
            raise ValueError("need four replicates, or two with known zero mean")
        self.k = int(k)
        self.zero_mean = zero_mean
        self.t = k if zero_mean else k//2
        n, r = np.shape(basis)
        self.rate = min(sqrt(n)/(r*k), (r*k*k)**(-1/3), 1/k)
        self.fit = f = ResidualOverlap(basis, tau=self.rate)
        self.e = f.root/sqrt(r)
        # Reconstruct B for the null second moment, removing the trace mode.
        rows = f.u[f.active]/np.sqrt(f.root)[:, None]
        b = (rows @ rows.T)**2
        shifted = b @ f.kernel - np.outer(self.e, self.e)
        self.dimension = float(np.sum(shifted**2))

    def _contrasts(self, y):
        f = self.fit
        y = np.asarray(y, dtype=float)
        if (y.ndim not in (2, 3) or y.shape[-2:] != (len(f.h), self.k)
                or not np.isfinite(y).all()):
            raise ValueError("expected finite n by k residual matrices")
        if not np.allclose(f.u @ (f.u.T @ y), y, atol=1e-8, rtol=1e-9):
            raise ValueError("observations outside the supplied subspace")
        if not self.zero_mean:
            y = (y[..., :2*self.t:2]-y[..., 1:2*self.t:2])/sqrt(2)
        return y

    def estimates(self, y):
        """Unclipped estimates of theta, H and mean variance for equal scales."""
        return self._statistics(self._contrasts(y))

    def _statistics(self, y):
        f = self.fit
        features = (y[..., f.active, :]**2).swapaxes(-2, -1)/f.root
        scale = np.mean(np.sum(y*y, axis=-2), axis=-1)/f.rank

        def cross(x):
            # Sum ordered pairs without constructing a t by t Gram matrix.
            others = x.sum(axis=-2, keepdims=True)-x
            return np.sum((x @ f.kernel)*others, axis=(-2, -1))/(f.rank*self.t*(self.t-1))

        centered = features-(features @ self.e)[..., None]*self.e
        return cross(features), cross(centered), scale

    def cutoff(self, alpha=.05, fourth=7.):
        """For unscaled H. Supply a fourth bound at least 3*(max variance)^2."""
        if not 0 < alpha < 1 or not 0 < fourth < float("inf"):
            raise ValueError("need 0 < alpha < 1 and positive finite fourth bound")
        return fourth/self.fit.rank*sqrt(2*self.dimension/(alpha*self.t*(self.t-1)))

    def score(self, y):
        """Scale-invariant statistic. Its Monte Carlo calibration assumes Gaussian null."""
        _, h, scale = self.estimates(y)
        return np.divide(h, scale**2, out=np.zeros_like(h), where=scale > 0)

    def gaussian_pvalue(self, y, *, rng, draws=999):
        """Plus-one p-value. Requires a spherical Gaussian null with equal scales."""
        if not isinstance(draws, (int, np.integer)) or draws < 1:
            raise ValueError("draws must be a positive integer")
        score = self.score(y)
        count = np.zeros_like(score, dtype=int)
        for start in range(0, draws, 64):
            batch = min(draws-start, 64)
            z = rng.normal(size=(batch, self.fit.rank, self.k))
            simulated = self.score(self.fit.u @ z)
            count += np.sum(simulated.reshape((batch,)+(1,)*score.ndim) >= score, axis=0)
        return (count+1)/(draws+1)

    def rotation_pvalue(self, y, *, rng, draws=999):
        """Rotate each contrast independently. Null directions must be uniform
        and independent conditional on lengths. Allows unequal Gaussian scales.
        """
        if not isinstance(draws, (int, np.integer)) or draws < 1:
            raise ValueError("draws must be a positive integer")
        x = self._contrasts(y)
        lengths = np.linalg.norm(x, axis=-2, keepdims=True)
        h = self._statistics(x)[1]
        count = np.zeros_like(h, dtype=int)
        for start in range(0, draws, 64):
            batch = min(draws-start, 64)
            directions = rng.normal(size=(batch, self.fit.rank, self.t))
            directions /= np.linalg.norm(directions, axis=1, keepdims=True)
            ref = self.fit.u @ directions
            ref = ref.reshape((batch,)+(1,)*h.ndim+ref.shape[1:])*lengths
            count += np.sum(self._statistics(ref)[1] >= h, axis=0)
        return (count+1)/(draws+1)


def raw_few(y, *, a=.5, b=1.5, fourth=9.):
    """Two or three unprojected replicates. Returns clipped theta and H estimates."""
    y = np.asarray(y, dtype=float)
    if y.ndim not in (2, 3) or not y.size or y.shape[-1] not in (2, 3):
        raise ValueError("expected n by 2 or n by 3 data, optionally batched")
    if not (0 < a < b and 3*b*b <= fourth < float("inf") and np.isfinite(y).all()):
        raise ValueError("check variance and fourth-moment bounds and data")
    d = (y[..., 0]-y[..., 1])**2/2
    scale = np.clip(d.mean(axis=-1), a, b)
    if y.shape[-1] == 2:
        theta = adaptive_overlap(y[..., 0], y[..., 1], a=a, b=b, fourth=fourth)
    else:
        theta = np.clip(np.mean(d*y[..., 2]**2, axis=-1), a*a, b*b)
    return theta, np.clip(theta-scale**2, 0, (b-a)**2/4)
