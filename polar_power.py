"""Quartic test on repeated elliptic affine polar blocks. See polar-power.md."""
from math import isqrt, sqrt
from statistics import NormalDist

import numpy as np


def _degree(q):
    if (not isinstance(q, (int, np.integer)) or q < 3 or
            any(q % j == 0 for j in range(2, isqrt(q)+1))):
        raise ValueError("q must be an odd prime")
    q = int(q)
    return (q-1)*(q*q+1)


def nonresidue(q):
    """Use the first positive nonsquare for the coordinate convention."""
    _degree(q)
    return next(i for i in range(2, int(q)) if pow(i, (int(q)-1)//2, int(q)) == q-1)


def coefficients(q, *, ridge=True):
    """Return coefficients of I, A, and the all-ones matrix in the weight."""
    d = _degree(q)
    q = int(q)
    h = q*q-q+1
    n = q**4
    theta = n/(n+2*d)
    f = 2/(d*d)
    s = theta*h/(q*q)
    return (f*s*(q-1)+(1/q**6 if ridge else 0.), f*(1-s), f*s*(d-q+1)/n)


def _spectrum(q):
    # The character of frequency (i,j,k,l) is in the negative space iff
    # -4ij-k^2+l^2/c vanishes and the frequency is nonzero.
    d = _degree(q)
    q = int(q)
    inv = pow(nonresidue(q), -1, int(q))
    i, j, k, l = np.ogrid[:q, :q, :q, :q]
    zero = (-4*i*j-k*k+inv*l*l) % q == 0
    eig = np.where(zero, -q*q+q-1, q-1)
    eig[0, 0, 0, 0] = d
    return eig


def score(x, q, *, chunk=256):
    """One vector arranged as (blocks, q**4), lexicographic vertices.

    The same empirical scale is used across all blocks. The score is not
    variance-normalized. Calibrate with independent draws under the null.
    """
    _degree(q)
    q = int(q)
    x = np.asarray(x, dtype=float)
    if (x.ndim != 2 or not x.size or x.shape[1] != q**4 or not np.isfinite(x).all()
            or not isinstance(chunk, (int, np.integer)) or chunk < 1):
        raise ValueError("use finite blocks by q**4 data and positive integer chunk")
    scale = np.max(np.abs(x))
    if not scale:
        return 0.
    energy = np.mean((x/scale)**2)
    a, b, j = coefficients(q)
    freq = _spectrum(q)
    total = 0.
    for offset in range(0, len(x), chunk):
        y = (x[offset:offset+chunk]/scale)**2/energy-1
        modes = np.fft.fftn(y.reshape((-1, q, q, q, q)), axes=(1, 2, 3, 4), norm="ortho")
        total += a*np.sum(y*y) + b*np.sum(np.abs(modes)**2*freq)
        total += j*np.sum(y.sum(axis=1)**2)
    # The diagonal term linear in y vanishes by global centering.
    return (total-2*(a+j)*x.size)/8


def pvalue(x, q, rng, draws=999):
    """Conservative Monte Carlo upper-tail rank under an unknown scalar null."""
    if not isinstance(draws, (int, np.integer)) or draws < 1:
        raise ValueError("draws must be a positive integer")
    observed = score(x, q)
    return (1+sum(score(rng.standard_normal(np.shape(x)), q) >= observed
                  for _ in range(draws)))/(draws+1)


def limiting_power(alpha, a, b, c, t):
    """Asymptotic minimax power at H >= t/d and blocks/q**6 -> c."""
    if not (0 < alpha < 1 and 0 < a < b and c > 0 and t >= 0
            and np.isfinite([a, b, c, t]).all()):
        raise ValueError("check level, variance bounds, block factor and separation")
    w = (b-a)/4
    if t > w*w:
        return 1.
    normal = NormalDist()
    return normal.cdf(normal.inv_cdf(alpha)+sqrt(2*c)*t/(b-t/w)**2)
