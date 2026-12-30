"""First conditional permutation shift. See edge-permutation.md."""
from math import comb, sqrt

import numpy as np


def cosine_variance(n):
    """Variance of the monic quartic zonal harmonic in dimension n."""
    return 24*(n-1)*(n+1)/(n*(n+2)**2*(n+4)**2*(n+6))


def dimension(n):
    return comb(n+3, 4)-comb(n+1, 2)


def fourth_scores(x, *, centered=True):
    """Return one normalized fourth moment per column of the last two axes.

    centered=True subtracts column means before normalization and uses plain
    permutations. False is for independent signed permutations, without
    centering. This is not the entry-sign-only model.
    """
    if np.iscomplexobj(x):
        raise ValueError("use real data")
    x = np.asarray(x, dtype=float)
    if x.ndim < 2 or not np.isfinite(x).all():
        raise ValueError("use a finite matrix or batch")
    m, p = x.shape[-2:]
    n = m-int(centered)
    if n < 3 or p < 2:
        raise ValueError("need sphere dimension >= 3 and at least two columns")
    scale = np.max(np.abs(x), axis=-2, keepdims=True)
    if np.any(scale == 0):
        raise ValueError("zero column")
    x = x/scale
    if centered:
        x = x-x.mean(axis=-2, keepdims=True)
    w = x*x
    energy = w.sum(axis=-2, keepdims=True)
    if np.any(energy == 0):
        raise ValueError("constant column after centering")
    f = ((w/energy)**2).sum(axis=-2)
    var = 24*(n-1)/((n+2)**2*(n+4)*(n+6))
    if centered:
        var *= (n-2)/(n+1)
    return (f-3*n/(m*(n+2)))/sqrt(var)


def score(x, *, centered=True):
    """Unit variance projected pair sum, asymptotically (chi-square_1 - 1)/sqrt(2)."""
    z = fourth_scores(x, centered=centered)
    return (z.sum(axis=-1)**2-(z*z).sum(axis=-1))/(2*sqrt(comb(z.shape[-1], 2)))


def shift(x, *, centered=True):
    """Asymptotic reference shift in eigenvalue units, conditional minus fresh."""
    z = score(x, centered=centered)
    m, p = np.shape(x)[-2:]
    n = m-int(centered)
    gamma = p/n
    b = (1+sqrt(gamma))**2
    return 4*sqrt(3)*b*z/(gamma**1.5*n**2*sqrt(dimension(n)))


def trace4_change(x, *, centered=True):
    """Exact change in expected fourth Gram trace given the permutation orbit."""
    z = score(x, centered=centered)
    m, p = np.shape(x)[-2:]
    n = m-int(centered)
    return 2*sqrt(comb(p, 2)*cosine_variance(n)/dimension(n))*z
