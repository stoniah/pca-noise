"""Residual rank-one detection for small, fixed m. See power.md and cap.md.

Uses dense matrices on the nonzero-leverage rows and enumerates all
binom(m,s) 2**(s-1) templates. The Monte Carlo calibration is asymptotic.
"""
import math
from operator import index

import numpy as np

from factor_orbit import orbit
from overlap import ResidualOverlap


def capped_square(x, limit):
    """Square until |x| reaches limit. Flatten smoothly by twice that value."""
    t = np.minimum(np.abs(x), 2*limit)
    return np.where(t <= limit, t**2, 2*limit**2 - (2*limit-t)**2)


def log_lr(edges, templates, delta):
    """Log likelihood ratio in the limiting experiment, vectorized by row."""
    delta = float(delta)
    if not (0 < delta < math.inf):
        raise ValueError("delta must be positive and finite")
    v = np.asarray(templates, dtype=float)
    scores = (np.asarray(edges, dtype=float) @ v.T)*delta
    return (np.logaddexp.reduce(scores, axis=-1) - math.log(len(v))
            - 0.5*delta**2*(v[0] @ v[0]))


def mixture_score(m, mixture):
    """Build a log likelihood score from (weight, subset size, shift length).

    The Gaussian shift length t equals sqrt(comb(s, 2)) * c / b.
    Compile the templates just once for repeated evaluation.
    """
    parts = []
    for weight, s, t in mixture:
        weight, t = float(weight), float(t)
        if not (0 <= weight < math.inf and 0 < t < math.inf):
            raise ValueError("need finite nonnegative weights and finite positive shifts")
        if weight:
            templates = np.array(list(orbit(m, s)), dtype=float)
            parts.append((weight, templates, t/math.sqrt(math.comb(s, 2))))
    if not parts:
        raise ValueError("empty mixture or no positive weights")
    total = math.fsum(p for p, _, _ in parts)

    def score(edges):
        value = -math.inf
        for p, templates, delta in parts:
            term = math.log(p)-math.log(total)+log_lr(edges, templates, delta)
            value = np.logaddexp(value, term)
        return value

    return score


class FactorTest:
    """Precompute the residual kernel once per fixed basis and variance bounds."""

    def __init__(self, basis, *, a=.5, b=1.5, loading_floor=None):
        self.a, self.b = float(a), float(b)
        if not (0 < self.a < self.b < math.inf):
            raise ValueError("require 0 < a < b < infinity")
        u = np.asarray(basis, dtype=float)
        if u.ndim != 2 or u.shape[1] < 1:
            raise ValueError("expected an n by r basis with positive rank")
        self.rank = u.shape[1]
        if loading_floor is None:
            self.limit = max(3., self.rank**(1/12))
            tau = self.rank**(-1/6)
        else:
            # Optional diverging floor in loading units, as in adaptation.md.
            if not (1 <= loading_floor < math.inf):
                raise ValueError("loading floor must be finite and at least one")
            bandwidth = min(self.rank**(1/12), float(loading_floor)**(1/3))
            self.limit = max(3., bandwidth)
            tau = bandwidth**(-2)
        self.fit = ResidualOverlap(u, tau=tau)

    def edges(self, residuals):
        """Return standardized raw inner products and the capped variance estimates."""
        y = np.asarray(residuals, dtype=float)
        if y.ndim != 2 or y.shape[1] < 2:
            raise ValueError("need at least two columns")
        fit = self.fit
        for col in y.T:
            fit._checked(col)
        root = fit.root[:, None]
        f = root*capped_square(y[fit.active]/root, self.limit)
        j, k = np.triu_indices(y.shape[1], 1)
        theta = np.clip((f.T @ fit.kernel @ f)[j, k]/self.rank,
                        self.a**2, self.b**2)
        return (y.T @ y)[j, k]/np.sqrt(self.rank*theta), theta

    def pvalue(self, residuals, *, s, c, rng, draws=999, reference="gaussian"):
        """Target at least s loadings of size sqrt(c) * rank**.25.

        Return a plus-one tail probability. Set s and c before viewing data.
        Use independent draws. A growing draw count gives the limiting envelope.
        """
        length = float(c)/self.b*math.sqrt(math.comb(s, 2))
        return self.mixture_pvalue(residuals, mixture=[(1, s, length)],
                                   rng=rng, draws=draws, reference=reference)

    def mixture_pvalue(self, residuals, *, mixture, rng, draws=999, reference="gaussian"):
        """Calibrate a fixed mixture of targets, in the units of mixture_score."""
        draws = index(draws)
        if draws < 1 or reference not in ("signs", "gaussian"):
            raise ValueError("need positive draws and either signs or gaussian")
        z, _ = self.edges(residuals)
        m = np.shape(residuals)[1]
        score = mixture_score(m, mixture)
        observed = score(z)
        if reference == "signs":
            t = np.clip(self.fit.u.T @ np.asarray(residuals, dtype=float),
                        -self.limit, self.limit)
            j, k = np.triu_indices(m, 1)
            norm = np.linalg.norm(t[:, j]*t[:, k], axis=0)
        hits = 0
        for start in range(0, draws, 128):
            size = min(128, draws-start)
            if reference == "gaussian":
                w = rng.standard_normal((size, len(z)))
            else:
                signs = 2*rng.integers(2, size=(size, *t.shape), dtype=np.int8)-1
                temp = t*signs
                raw = (temp.swapaxes(-1, -2) @ temp)[:, j, k]
                w = np.divide(raw, norm, out=np.zeros_like(raw), where=norm > 0)
            ref = score(w)
            hits += np.count_nonzero((ref >= observed) |
                                     np.isclose(ref, observed, atol=1e-14, rtol=1e-12))
        return (hits+1)/(draws+1)
