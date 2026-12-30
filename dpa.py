"""Deterministic parallel analysis on the covariance eigenvalue scale.

Pass column mean squares and the row count. The weighted input uses counts
summing to the original number of columns. All computations are floating point.
"""
import math
from statistics import NormalDist

import numpy as np


def _data(t, n):
    t = np.asarray(t, dtype=float)
    if (t.ndim != 1 or not t.size or not np.isfinite(t).all() or t.min() < 0
            or not isinstance(n, (int, np.integer)) or n <= 0):
        raise ValueError("use finite nonnegative mean squares and positive integer n")
    return t


def edge(t, n, counts=None):
    """Return the upper MP edge and its minimizing pole coordinate q."""
    t = _data(t, n)
    w = np.ones_like(t) if counts is None else np.asarray(counts, dtype=float)
    if w.shape != t.shape or not np.isfinite(w).all() or w.min() <= 0:
        raise ValueError("need a positive finite count per node")
    v = t.max()
    if v == 0:
        return 0., 0.
    z = t/v
    # Search in the gap from the largest pole to avoid cancellation.
    gap = 1.-z
    lo, hi = 0., math.sqrt(w.sum()/n)
    for _ in range(64):
        h = (lo+hi)/2
        if w @ ((z/(h+gap))**2) > n:
            lo = h
        else:
            hi = h
        if hi-lo <= 4*np.finfo(float).eps*hi:
            break
    q = 1.+hi
    return float(v*q*(1.+w @ (z/(hi+gap))/n)), float(v*q)


def quantile_edge(t, n, size=100):
    """Interior quantile approximation with equal masses, for comparison."""
    t = _data(t, n)
    if not isinstance(size, int) or size < 2:
        raise ValueError("need at least two quantiles")
    if len(t) <= size:
        return edge(t, n)[0]
    nodes = np.quantile(t, np.arange(1, size+1)/(size+1), method="hazen")
    return edge(nodes, n, np.full(size, len(t)/size))[0]


def _quadrature(x, order):
    # Gaussian quadrature for the empirical measure on one interval.
    # Reorthogonalize the Krylov basis. Stop at numerical rank deficiency.
    unique, mult = np.unique(x, return_counts=True)
    if len(unique) <= order:
        return unique, mult.astype(float)
    mid = unique[0]+(unique[-1]-unique[0])/2
    radius = (unique[-1]-unique[0])/2
    a = (unique-mid)/radius
    vec = np.sqrt(mult/len(x))
    basis = [vec]
    for _ in range(1, order):
        vec = a*basis[-1]
        for _ in range(2):
            for col in basis:
                vec -= (col @ vec)*col
        norm = np.linalg.norm(vec)
        if norm <= 32*np.finfo(float).eps:
            break
        basis.append(vec/norm)
    q = np.array(basis)
    h = (q*a) @ q.T
    z, rot = np.linalg.eigh((h+h.T)/2)
    weights = rot[0]**2
    keep = weights > 0
    nodes = np.clip(mid+radius*z[keep], unique[0], unique[-1])
    return nodes, weights[keep]*(len(x)/weights[keep].sum())


def compress(t, n, order=8):
    """Keep one maximum and match local moments on dyadic gap intervals."""
    t = _data(t, n)
    if not isinstance(order, int) or order < 1:
        raise ValueError("order must be a positive integer")
    v = t.max()
    if v == 0:
        return np.array([0.]), np.array([float(len(t))])
    rest = np.delete(t, t.argmax())
    ratio = ((v-rest)/v)*math.sqrt(n)
    group = np.maximum(0, np.frexp(ratio)[1])
    nodes, counts = [np.array([v])], [np.ones(1)]
    for j in np.unique(group):
        x, w = _quadrature(rest[group == j], order)
        nodes.append(x)
        counts.append(w)
    return np.concatenate(nodes), np.concatenate(counts)


def critical_shift(w):
    """One real critical pole, on the soft-edge fluctuation scale."""
    if w == math.inf:
        return 0.
    if not math.isfinite(w):
        raise ValueError("use finite w or positive infinity")
    # y^2+1/(y+w) is strictly convex for y+w > 0.
    # Search in the smaller of y and y+w to avoid cancellation at the pole.
    lo, hi = 0., 1.
    if w >= 1:
        hi = .5/w/w
    elif w <= -1:
        hi = math.sqrt(.5/(-w))
    for _ in range(60):
        h = (lo+hi)/2
        y, gap = h+max(-w, 0.), h+max(w, 0.)
        if y*gap*gap < .5:
            lo = h
        else:
            hi = h
    y = hi+max(-w, 0.)
    return y*y + 1/(hi+max(w, 0.))


def isolated_cutoff(t, n, alpha=.05, fitted_edge=None):
    """Corrected cutoff for one separated column and a common background scale.

    The first column is the designated high-variance column. This approximation
    has no guarantee in the critical window, for ties or for multiple spikes.
    """
    t = _data(t, n)
    if len(t) < 2 or not 0 < alpha < 1:
        raise ValueError("need at least two columns and 0 < alpha < 1")
    s, scale = t[0], np.mean(t[1:])
    gamma = (len(t)-1)/n
    if scale <= 0 or s <= scale*(1+math.sqrt(gamma)) or s <= max(t[1:]):
        raise ValueError("first column must be uniquely largest and above transition")
    a = 1-gamma/(s/scale-1)**2
    z = -NormalDist().inv_cdf(alpha)
    b = edge(t, n)[0] if fitted_edge is None else fitted_edge
    return float(b+s*math.sqrt(a/n)*(math.sqrt(2*(1-a))*z-2))


def star_statistic(x):
    """Sum squared uncentered correlations with a prespecified first column."""
    x = np.asarray(x, dtype=float)
    if x.ndim != 2 or min(x.shape) < 2 or not np.isfinite(x).all():
        raise ValueError("need a finite matrix with at least two rows and columns")
    lengths = np.linalg.norm(x, axis=0)
    if lengths.min() <= 0:
        raise ValueError("zero-length column")
    r = ((x[:, 0]/lengths[0]) @ x[:, 1:])/lengths[1:]
    return float(x.shape[0]*(r @ r))


def _bidiagonal(n, q, draws, rng):
    # Squared diagonal and subdiagonal of a Gaussian bidiagonal reduction.
    # Pad the diagonal by zero for a tall matrix.
    length = min(n, q+1)
    diagonal = np.zeros((length, draws))
    k = min(n, q)
    diagonal[:k] = rng.chisquare(np.arange(q, q-k, -1)[:, None], size=(k, draws))
    lower = rng.chisquare(np.arange(n-1, n-length, -1)[:, None],
                          size=(length-1, draws))
    return diagonal, lower


def _crossings(diagonal, lower, s, energy, observed):
    # Test positive definiteness by tridiagonal pivots. A failed pivot means
    # the reference reaches the observation, including equality.
    scale = energy/(diagonal.sum(axis=0)+lower.sum(axis=0))
    gap = observed/scale
    pivot = (observed-s)/scale-diagonal[0]
    exceeds = pivot <= 0
    for j in range(len(lower)):
        pivot = (gap-diagonal[j+1]-lower[j]
                 -diagonal[j]*lower[j]/np.where(exceeds, 1., pivot))
        exceeds |= pivot <= 0
    return exceeds


def conditional_pvalue(n, p, s, energy, observed, *, rng, draws=999):
    """Conditional rank of a top eigenvalue under a spherical Gaussian background.

    s = first column squared length / n, energy = remaining squared lengths
    summed / n, observed = largest eigenvalue of X.T @ X / n. Prespecify the
    exceptional column. The background must be independent of that column.
    """
    if not all(isinstance(a, (int, np.integer)) and a > 0 for a in (n, p, draws)):
        raise ValueError("use positive integer dimensions and draw count")
    if min(n, p) < 2 or not all(math.isfinite(a) for a in (s, energy, observed)):
        raise ValueError("need finite inputs and at least two rows and columns")
    if s < 0 or energy <= 0 or observed < 0:
        raise ValueError("invalid energy or eigenvalue")
    if observed <= s or (p == 2 and s == 0):
        # With one background column and a zero first column every draw ties.
        return 1.
    at_least = 0
    for start in range(0, draws, 1024):
        diag, low = _bidiagonal(n, p-1, min(1024, draws-start), rng)
        at_least += int(_crossings(diag, low, s, energy, observed).sum())
    return (1+at_least)/(1+draws)
