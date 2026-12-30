"""Two independent raw columns. See tradeoff.md and shifted.md.

All formulas take the original data units. The variance and fourth-moment
bounds are prespecified. Batched arrays have one experiment per row.
"""
from math import factorial, isfinite, log1p, sqrt
from statistics import NormalDist

import numpy as np


def _inputs(x, y, a, b, fourth):
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    if x.shape != y.shape or x.ndim not in (1, 2) or not x.size:
        raise ValueError("need matching nonempty vectors or batches")
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError("need finite data")
    if not (0 < a < b < float("inf") and isfinite(fourth) and fourth >= 3*b*b):
        raise ValueError("need 0 < a < b and a finite fourth moment bound >= 3*b*b")
    return x, y, x.shape[-1]


def adaptive_overlap(x, y, *, a=.5, b=1.5, fourth=9., clip=True):
    """Estimate the noise-only variance of the inner product divided by n."""
    x, y, n = _inputs(x, y, a, b, fourth)
    ordered = np.sort((x*y)**2, axis=-1)
    # Index i retains the i smallest squared products.
    sums = np.concatenate((np.zeros_like(ordered[..., :1]),
                           ordered.cumsum(axis=-1)), axis=-1)
    penalty = 2*fourth*np.sqrt(np.arange(n, -1, -1)/n)
    result = np.min(sums/n+penalty, axis=-1)
    return np.clip(result, a*a, b*b) if clip else result


def fourth_multiplier(lower, moment, alpha):
    """Conservative explicit constant for normalized columns."""
    normal = NormalDist()
    z = -normal.inv_cdf(alpha/2)
    c = min((1-alpha)/4, z*normal.pdf(z)*np.exp(-.5)/18)
    d4 = sqrt(factorial(4))*(sqrt(2)/lower)**4
    d6 = sqrt(factorial(6))*(sqrt(2)/lower)**6
    factor = 27*(moment**2+moment)
    error = factor*(d4/6+d6*18/4+d4**2*18/(72*c))
    return 32*(1+error)/(1-alpha)


def decision(x, y, *, rng, alpha=.05, a=.5, b=1.5, fourth=9.,
             homogeneous=False, budget=None, details=False):
    """One randomized level decision per experiment. The guarantees are asymptotic.

    Set homogeneous=True only when the two variances are individually constant
    across rows. The fourth-moment bound applies to each centered noise entry.
    """
    x, y, n = _inputs(x, y, a, b, fourth)
    if not 0 < alpha < 1:
        raise ValueError("alpha must be strictly between zero and one")
    if homogeneous and budget is not None:
        raise ValueError("the constant-variance rule takes no budget")
    x, y = x/sqrt(b), y/sqrt(b)
    moment = fourth/b**2
    w = x*y
    sx, sy = np.mean(x*x, axis=-1), np.mean(y*y, axis=-1)
    raw = np.mean(w*w, axis=-1)
    if homogeneous:
        variance = sx*sy
    else:
        d = n**(1/3) if budget is None else float(budget)
        if not 1 <= d <= n**(1/3)*(1+1e-14):
            raise ValueError("budget must be in [1, n^(1/3)]")
        limit = 2*sqrt(n)/d
        cushion = moment**2/(4*limit**2)+1/d
        variance = np.minimum(raw, np.mean(np.minimum(w*w, limit**2), axis=-1)+cushion)
    sigma = .25*log1p(n)
    cutoff = -NormalDist().inv_cdf(alpha/2)*np.sqrt(variance+sigma**2/n)
    score = abs(w.sum(axis=-1)+sigma*rng.standard_normal(np.shape(raw)))/sqrt(n)
    energy = np.maximum(sx, sy) > 4
    f = np.mean((x*x)**2+(y*y)**2, axis=-1)/n
    k = fourth_multiplier(a/b, moment, alpha)
    chance = np.minimum(1., k*np.maximum(0., f-2*moment/sqrt(n)))
    extra = rng.random(np.shape(raw)) < chance
    reject = energy | extra | (score > cutoff)
    if details:
        return reject, (score > cutoff), energy, extra, variance*b**2
    return reject
