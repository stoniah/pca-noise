"""Two projected columns. Dense reference implementation for modest n.

The input basis is fixed independently of the noise and spans the residual
space. Supply projected columns, not estimates of the original errors.
See overlap.md and residual-test.md for the model and limitations.
"""
import math

import numpy as np


class ResidualOverlap:
    def __init__(self, basis, tau=None):
        u = np.asarray(basis, dtype=float)
        if u.ndim != 2 or not (1 <= u.shape[1] <= u.shape[0]):
            raise ValueError("need a nonempty n by r basis")
        n, r = u.shape
        if not np.allclose(u.T @ u, np.eye(r), atol=1e-10, rtol=1e-10):
            raise ValueError("basis columns must be orthonormal")
        self.u = u.copy()
        self.rank = r
        self.tau = min(math.sqrt(n)/r, r**(-1/3)) if tau is None else float(tau)
        if not 0 < self.tau <= 1:
            raise ValueError("require 0 < tau <= 1")
        self.h = np.einsum("ij,ij->i", u, u)
        self.active = self.h > 0
        self.root = np.sqrt(self.h[self.active])
        rows = u[self.active]
        # B_ij = P_ij^2 / sqrt(P_ii P_jj). Scale the rows first to
        # avoid squaring tiny projection entries before normalization.
        a = rows / np.sqrt(self.root)[:, None]
        b = (a @ a.T)**2
        self.kernel = (1 + self.tau) * np.linalg.solve(
            b + self.tau*np.eye(len(b)), np.eye(len(b)))

    def _checked(self, values):
        x = np.asarray(values, dtype=float)
        if x.ndim != 1 or len(x) != len(self.h) or not np.isfinite(x).all():
            raise ValueError("expected one finite residual per row")
        if not np.allclose(self.u @ (self.u.T @ x), x, atol=1e-9, rtol=1e-9):
            raise ValueError("column is outside the supplied residual space")
        return x

    def _squares(self, y):
        return y[self.active]**2 / self.root

    def estimate(self, y, z, *, clip=True):
        """Estimate Var(y.T @ z) / rank. Clipping uses the note's variance class."""
        a = self._squares(self._checked(y))
        b = self._squares(self._checked(z))
        value = float(a @ self.kernel @ b) / self.rank
        return min(2.25, max(0.25, value)) if clip else value

    def pvalues(self, y, z, *, rng, draws=999):
        """Normal and variance-adjusted Monte Carlo tails under the null.

        The empirical reference is a calibrated scalar cross product.
        Returns (normal tail, plus-one tail). Neither is finite-sample exact.
        """
        if draws < 1:
            raise ValueError("draws must be positive")
        y, z = self._checked(y), self._checked(z)
        theta = self.estimate(y, z)
        score = abs(float(y @ z)) / math.sqrt(self.rank * theta)
        normal = math.erfc(score / math.sqrt(2))
        weights = (self.u.T @ y) * (self.u.T @ z)
        length = np.linalg.norm(weights)
        if length == 0:
            return normal, 1.
        weights /= length
        count = 0
        for start in range(0, draws, 512):
            signs = rng.integers(2, size=(min(512, draws-start), self.rank), dtype=np.int8)
            values = np.abs((2*signs - 1) @ weights)
            # Treat very close comparisons conservatively in floating point.
            count += int(np.count_nonzero((values >= score) |
                                         np.isclose(values, score, rtol=1e-12, atol=1e-14)))
        return normal, (1+count)/(1+draws)
