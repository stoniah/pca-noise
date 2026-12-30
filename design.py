"""A design check and a uniform factor test for modest matrices.

See design.md. Calibration needs the design condition there. No finite-sample
validity is claimed. NumPy and SciPy are required. The pilot and the reference
draws must be independent of the data.
"""
import math
from dataclasses import dataclass
from operator import index

import numpy as np
from scipy.optimize import minimize

from factor import FactorTest, mixture_score


@dataclass
class Fit:
    matrix: np.ndarray
    lower: float
    upper: float
    guard: float
    gap: float


def _basis(basis):
    u = np.asarray(basis, dtype=float)
    if u.ndim != 2 or not (1 <= u.shape[1] <= len(u)):
        raise ValueError("need a nonempty n by r basis")
    if not np.allclose(u.T @ u, np.eye(u.shape[1]), atol=1e-10, rtol=1e-10):
        raise ValueError("basis columns must be orthonormal")
    return u


def fit_direction(basis, x):
    """Bound q(x) and fit the quadratic estimator. x has r coordinates."""
    u = _basis(basis)
    n, r = u.shape
    x = np.asarray(x, dtype=float)
    if x.shape != (r,) or not np.isfinite(x).all():
        raise ValueError("need a finite vector in residual coordinates")
    target = np.outer(x, x)/r

    def matrix(t):
        return u.T @ (t[:, None]*u)

    def adjoint(a):
        return np.einsum("ij,ij->i", u @ a, u)

    def objective(t):
        residual = matrix(t)-target
        return 0.5*np.sum(residual**2), adjoint(residual)

    fit = minimize(objective, np.zeros(n), method="L-BFGS-B", jac=True,
                   bounds=[(-1., 1.)]*n,
                   options=dict(gtol=1.e-11, ftol=1.e-15, maxiter=3000))
    t = np.clip(fit.x, -1., 1.)
    a = matrix(t)
    h = np.sum(np.abs(adjoint(target-a)))
    norm = np.linalg.norm(a)
    inner = np.sum(a*target)
    guard = norm**2+h
    gap = guard-inner
    # The first-order gap, rather than a solver status, is the proof condition.
    if not (np.isfinite(gap) and -1.e-9 <= gap <= 1/r):
        raise ArithmeticError(f"unresolved projection gap {gap}: {fit.message}")
    lower = max(0., inner/max(1., norm))
    upper = min(np.linalg.norm(target), norm+h)
    return Fit(a, lower, upper, guard, gap)


class UniformFactorTest:
    """Union of one capped and m conditional comparisons. See design.md."""

    def __init__(self, basis, *, rng, a=.5, b=1.5):
        u = _basis(basis)
        n, r = u.shape
        self.pilot = fit_direction(u, rng.standard_normal(r))
        self.scale = min(1., math.sqrt(r+2*n)/r, self.pilot.upper+r**(-.25))
        self.threshold = self.scale**(1/6)
        self.base = FactorTest(u, a=a, b=b, loading_floor=self.scale**(-1/48))

    def comparisons(self, residuals):
        """Return m+1 rows of standardized edges, or None for a guard rejection."""
        base = self.base
        y = np.asarray(residuals, dtype=float)
        capped, theta = base.edges(y)
        r, m = base.rank, y.shape[1]
        u = base.fit.u
        x = u.T @ y
        if np.any(np.sum(x*x, axis=0) > (base.b+1)*r):
            return None
        j, k = np.triu_indices(m, 1)
        raw = (x.T @ x)[j, k]/math.sqrt(r)
        rows = [capped]
        for anchor in range(m):
            fit = fit_direction(u, x[:, anchor])
            if fit.guard > self.threshold:
                return None
            variance = np.einsum("ij,ij->j", x, fit.matrix @ x)
            variance = np.clip(variance, base.a**2, base.b**2)
            v = np.where(j == anchor, variance[k], np.where(k == anchor, variance[j], theta))
            rows.append(raw/np.sqrt(v))
        return np.stack(rows)

    def pvalue(self, residuals, *, mixture, rng, draws=1999):
        """Gaussian Monte Carlo. The mixture uses (weight, subset size, length)."""
        draws = index(draws)
        if draws < 1:
            raise ValueError("need a positive number of reference draws")
        m = np.shape(residuals)[1]
        score = mixture_score(m, mixture)
        rows = self.comparisons(residuals)
        if rows is None:
            return 0.
        observed = np.max(score(rows))
        hits = 0
        for start in range(0, draws, 128):
            ref = score(rng.standard_normal((min(128, draws-start), rows.shape[1])))
            hits += np.count_nonzero((ref >= observed) |
                                     np.isclose(ref, observed, atol=1e-14, rtol=1e-12))
        return (hits+1)/(draws+1)
