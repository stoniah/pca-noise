"""Conditional CDF approximation from a reusable white Gaussian reference.

See fixed-calibration.md for assumptions, the risk guarantee and its limits.
The returned CDF is not an exact randomization p-value.
"""
from dataclasses import dataclass
from math import sqrt
from operator import index

import numpy as np
from scipy.linalg import eigvalsh_tridiagonal
from scipy.linalg.lapack import dsterf
from scipy.optimize import isotonic_regression

from edge_signs import _fixed_cells, _fixed_cubic, _fixed_quartic, edge


@dataclass(frozen=True)
class Scores:
    """Normalizations for the second and third spectral harmonics."""

    n: int
    p: int

    def __post_init__(self):
        n, p = index(self.n), index(self.p)
        if min(n, p) < 3:
            raise ValueError("the two-score reference needs both dimensions >= 3")
        object.__setattr__(self, "n", n)
        object.__setattr__(self, "p", p)

    @property
    def constants(self):
        n, p = self.n, self.p
        N = n*p
        mu = (n+p+1)/(N+2)
        tau = sqrt(4*(n-1)*(p-1)*(n+2)*(p+2)/((N+2)**2*(N+4)*(N+6)))
        a = 3*(n+p+2)/(N+8)
        b = (4*a*(n+p+1)-6)/(6*(N+4))
        s = sqrt(6*(n-2)*(n-1)*(n+2)*(n+4)*(p-2)*(p-1)*(p+2)*(p+4)
                 / ((N+2)*(N+4)**2*(N+6)*(N+8)**2*(N+10)))
        return mu, tau, a, b, s

    @property
    def multipliers(self):
        n, p = self.n, self.p
        return np.array([2*(n+p+1)/((n+2)*(p+2)),
                         4*(2*n*n+3*n*p+6*n+2*p*p+6*p-4)
                         / ((n+2)*(n+4)*(p+2)*(p+4))])

    def normalized(self, second, third):
        mu, tau, a, b, s = self.constants
        return np.stack(((second-mu)/tau, (third-a*second+b)/s), axis=-1)

    def signed(self, x):
        """Conditional scores from entry magnitudes. Last axes must be n,p."""
        cells = _fixed_cells(x)
        if cells.shape[-2:] != (self.n, self.p):
            raise ValueError("reference and observation dimensions differ")
        rows, cols, second, _ = _fixed_quartic(cells)
        return self.normalized(second, _fixed_cubic(cells, rows, cols))

    def conservative_weight(self, size):
        """Common shrinkage giving strict expected integrated risk reduction."""
        if index(size) < 2:
            raise ValueError("need at least two reference draws")
        n, p = self.n, self.p
        tau = self.constants[1]
        r = self.multipliers
        ratio = r[0]/r.sum()*(p*tau/(2*(p-max(1, p/n))))**2
        return ratio/(ratio+1/(size-1))


def draw_spectra(model, size, rng):
    """Standardized largest eigenvalues and full scores via real beta-Laguerre."""
    if index(size) < 1:
        raise ValueError("need positive size")
    n, p = model.n, model.p
    m, big = sorted((n, p))
    b, h = edge(n, p)
    y = np.empty(size)
    q = np.empty((size, 2))
    for start in range(0, size, 2048):
        batch = min(2048, size-start)
        d = rng.chisquare(big-np.arange(m), size=(batch, m))
        e = rng.chisquare(m-1-np.arange(m-1), size=(batch, m-1))
        off2 = d[:, :-1]*e
        diag = d
        diag[:, 1:] += e
        trace = diag.sum(1)
        second = ((diag**2).sum(1)+2*off2.sum(1))/trace**2
        third = ((diag**3).sum(1)
                 + 3*(off2*(diag[:, :-1]+diag[:, 1:])).sum(1))/trace**3
        q[start:start+batch] = model.normalized(second, third)
        for i, (row, off) in enumerate(zip(diag, np.sqrt(off2))):
            if m <= 48:
                vals, info = dsterf(row, off)
                if info:
                    raise ArithmeticError(f"tridiagonal eigensolver returned {info}")
                top = vals[-1]
            else:
                top = eigvalsh_tridiagonal(row, off, select="i",
                                           select_range=(m-1, m-1))[0]
            y[start+i] = (p*top/trace[i]-b)/h
    return y, q


@dataclass(frozen=True)
class Reference:
    """Step function knots and calibration coefficients for one dimension pair."""

    model: Scores
    knots: np.ndarray
    baseline: np.ndarray
    coefficients: np.ndarray
    size: int

    def cdf(self, x, weight=None):
        """Return cumulative probabilities at self.knots for one matrix.

        The default uses conservative shrinkage. Unit weight uses the full
        empirical coefficients and does not have the same all-sizes guarantee.
        """
        z = self.model.signed(x)
        if z.ndim != 1:
            raise ValueError("pass one matrix at a time")
        if weight is None:
            weight = self.model.conservative_weight(self.size)
        if not np.isfinite(weight) or not 0 <= weight <= 1:
            raise ValueError("weight must lie in [0,1]")
        raw = self.baseline + self.coefficients @ (weight*z)
        if len(raw) == 1:
            return np.ones(1)
        levels = isotonic_regression(raw[:-1], weights=np.diff(self.knots)).x
        return np.r_[np.clip(levels, 0, 1), 1.0]

    def evaluate(self, x, threshold, weight=None):
        """Right-continuous CDF on the standardized edge scale."""
        vals = self.cdf(x, weight)
        if np.any(np.isnan(threshold)):
            raise ValueError("invalid threshold")
        return np.r_[0.0, vals][np.searchsorted(self.knots, threshold, side="right")]


def fit(n, p, size, rng):
    """Use iid reference draws independent of all future test matrices."""
    model = Scores(n, p)
    if index(size) < 2:
        raise ValueError("need at least two reference draws")
    y, q = draw_spectra(model, size, rng)
    order = np.argsort(y)
    knots, counts = np.unique(y[order], return_counts=True)
    ends = counts.cumsum()
    coefs = (q[order]-q.mean(0)).cumsum(0)[ends-1]/(size-1)
    coefs[-1] = 0
    return Reference(model, knots, ends/size, coefs, size)
