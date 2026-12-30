"""Two independent columns, no fitted means. See smoothing.md and screening.md."""
import math
from operator import index

import numpy as np


def screen(x, y, b):
    """Large-coordinate check in the unprojected factor model."""
    n = x.shape[-1]
    threshold = 3*math.sqrt(n)/math.log1p(n)**.25
    return ((np.max(abs(x), axis=-1) > math.sqrt(b)*threshold)
            | (np.max(abs(y), axis=-1) > math.sqrt(b)*threshold)
            | (np.max(abs(x*y), axis=-1) > b*threshold))


def pvalues(x, y, *, rng, b=1.5, draws=999, jitter=None, screened=False):
    """Raw inner products with independent Gaussian noise added to every copy.

    Supply two vectors or two batches of rows of equal shape (batch, n).
    jitter is a standard deviation in raw sum units, zero for ordinary flips.
    Use b for the fixed positive upper variance bound on each column entry.
    A screen hit returns zero. This is an asymptotic test under centered noise.
    """
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    if x.shape != y.shape or x.ndim not in (1, 2) or not x.size:
        raise ValueError("need matching nonempty vectors or batches")
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError("need finite data")
    n = x.shape[-1]
    draws = index(draws)
    b = float(b)
    if draws < 1 or not 0 < b < math.inf:
        raise ValueError("need positive draws and a positive finite variance bound")
    sigma = b*.25*math.log1p(n) if jitter is None else float(jitter)
    if not 0 <= sigma < math.inf:
        raise ValueError("jitter must be nonnegative and finite")
    w = np.atleast_2d(x*y)
    m = len(w)
    observed = abs(w.sum(axis=1)+sigma*rng.standard_normal(m))
    hits = np.zeros(m, dtype=np.int64)
    # Stream across both observations and references to bound extra memory.
    for i in range(0, m, 128):
        v = w[i:i+128]
        k = len(v)
        chunk = max(1, min(256, 2**22//(k*n)))
        for j in range(0, draws, chunk):
            length = min(chunk, draws-j)
            signs = 2*rng.integers(2, size=(k, length, n), dtype=np.int8)-1
            t = np.einsum("ijk,ik->ij", signs, v)
            ref = abs(t+sigma*rng.standard_normal(t.shape))
            target = observed[i:i+k, None]
            equal = np.isclose(ref, target, rtol=1e-12, atol=1e-14) if not sigma else False
            hits[i:i+k] += ((ref >= target) | equal).sum(axis=1)
    p = (1+hits)/(1+draws)
    if screened:
        p = np.where(screen(x, y, b), 0., p)
    return p if x.ndim == 2 else p.item()
