"""Known Gaussian loadings, unit marginal variances. See folded-factors.md."""
from math import erf, sqrt
from typing import NamedTuple

import numpy as np


class Terms(NamedTuple):
    d2: float
    triangles: float
    edges6: float
    signed: float


def _rows(b):
    b = np.asarray(b, dtype=float)
    if b.ndim == 1:
        b = b[:, None]
    if (b.ndim != 2 or not b.size or not np.isfinite(b).all()
            or np.any(np.linalg.norm(b, axis=1) > 1+1e-14)):
        raise ValueError("use finite loading vectors of norm at most one")
    return b


def terms(b, *, stream=False):
    """D^2, A, B and C. The optional streaming path uses O(k^6) space for k factors.

    Use the default dense calculation for nearly orthogonal loading vectors.
    The streaming contractions can suffer cancellation there.
    """
    b = _rows(b)
    if not stream:
        gram = b @ b.T
        np.fill_diagonal(gram, 0)
        w = gram**2
        cubic = gram*w
        return Terms(float((w*w).sum()/2), float(((w @ w)*w).sum()/6),
                     float((w**3).sum()/2), float(((cubic @ cubic)*gram).sum()/2))
    k2 = b.shape[1]**2
    m = np.zeros((k2, k2))
    pairs = np.zeros_like(m)
    k3 = b.shape[1]**3
    cubes = np.zeros((k3, k3))
    cross = np.zeros((k3, b.shape[1]))
    centered = np.zeros_like(cubes)
    endpoint = np.zeros_like(cross)
    d2 = tri = six = signed = 0.
    for row in b:
        f = np.outer(row, row).ravel()
        mf = m @ f
        t = np.outer(f, row).ravel()
        mt = cubes @ t
        d2 += f @ mf
        tri += f @ pairs @ f
        six += t @ mt
        # A signed triangle uses two cubic edges and one linear edge.
        # Split according to whether the new vertex joins both cubic edges.
        signed += t @ centered @ t + t @ endpoint @ row
        pairs += np.outer(mf, f)
        centered += np.outer(cross @ row, t)
        endpoint += np.outer(mt, row) + np.outer(t, t @ cross)
        m += np.outer(f, f)
        cubes += np.outer(t, t)
        cross += np.outer(t, row)
    return Terms(float(d2), float(tri), float(six), float(signed))


def tv_approx(n, info, *, corrected=True):
    """Asymptotic TV for n iid rows and small D. No finite-sample guarantee."""
    if not isinstance(n, (int, np.integer)) or n <= 0:
        raise ValueError("use a positive integer number of rows")
    d2, tri, six, signed = info
    v = d2+5*tri-4*six-24*signed if corrected else d2
    if not np.isfinite([*info, v]).all() or min(d2, tri, six, v) < 0 or (d2 > 0 and not v):
        raise ValueError("check D, the small-D regime and the precision of the terms")
    return erf(sqrt(n*v/8))


def score(x, b):
    """One fourth-degree score per row. x may contain signs or absolute values.

    Only the magnitudes matter. Columns must already have unit marginal
    variance under both hypotheses, using the specified population scales.
    """
    b = _rows(b)
    x = np.asarray(x, dtype=float)
    if x.ndim not in (1, 2) or not x.size or x.shape[-1] != len(b) or not np.isfinite(x).all():
        raise ValueError("expected finite values with one column per loading")
    h = (np.atleast_2d(x)**2-1)/sqrt(2)
    cum = np.zeros((len(h), b.shape[1]**2))
    out = np.zeros(len(h))
    for j, row in enumerate(b):
        f = np.outer(row, row).ravel()
        out += h[:, j]*(cum @ f)
        cum += h[:, j, None]*f
    return float(out[0]) if x.ndim == 1 else out
