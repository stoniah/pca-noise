"""Unknown dominant factor coordinate. See hub.md for the model and guarantees."""
from functools import lru_cache

import numpy as np
from scipy.special import betaincc


@lru_cache(maxsize=16)
def _constants(n, p):
    q = p-1
    logp = np.log(p)
    root = np.sqrt(2*logp)
    top = np.arange(1, q+1)
    cut = np.sqrt((2*(top+1)*logp+top*np.log(logp)+4*np.log(top*logp))/(1-1/logp))
    grid = np.unique(np.r_[np.arange(1, int(logp**2.5/32)+1)/logp**2, .5, 1.])
    levels = np.sqrt(2*logp*np.arange(1, int(np.ceil(logp))+1)/np.ceil(logp))
    expected = q*betaincc(.5, (n-1)/2, np.minimum(1., levels**2/n))
    exponent = logp+4*np.log(logp)
    denom = np.sqrt(2*exponent*expected)+exponent
    return q, logp, root, cut, grid, levels, expected, denom


def scores(x):
    """Return combined score, raw largest absolute scaled correlation and
    maximum centered sum of squares. Columns are prespecified mean-zero data.
    """
    x = np.asarray(x, dtype=float)
    if x.ndim != 2 or x.shape[0] < 2 or x.shape[1] < 3 or not np.isfinite(x).all():
        raise ValueError("use finite data with n >= 2 and p >= 3")
    n, p = x.shape
    scale = np.max(np.abs(x), axis=0)
    if scale.min() <= 0:
        raise ValueError("zero column")
    x = x/scale
    x = x/np.linalg.norm(x, axis=0)
    z = np.sqrt(n)*np.abs(x.T @ x)
    np.fill_diagonal(z, 0)
    q, logp, root, cut, grid, levels, expected, denom = _constants(n, p)
    largest = z.max()
    coherence = (largest**2-4*logp+np.log(logp)+np.log(8*np.pi))/2
    ordered = np.sort(z, axis=1)[:, :0:-1]
    cumulative = np.cumsum(ordered**2, axis=1)
    top = root*np.max(np.sqrt(cumulative)-cut)
    counts = np.array([(ordered > level).sum(axis=1).max() for level in levels])
    hc = logp*(np.max((counts-expected)/denom)-1)
    clipped = np.minimum(ordered, 8*np.sqrt(logp))
    quadratic = np.max((cumulative[:, -1]-q)/np.sqrt(2*q))
    # A separate quadratic tail bound keeps the untransformed row sum
    # competitive at moderate p. The log correction vanishes in size.
    excess = max(0., quadratic*np.sqrt(2/q))
    energy = q/2*(excess-np.log1p(excess))-logp+.5*np.log(4*np.pi/logp)
    smooth = np.max(((clipped*clipped).sum(axis=1)-q)/np.sqrt(2*q))
    for t in grid:
        # exp(-t^2/2)*cosh(t*z)-1, avoiding cancellation for small t.
        a = np.expm1(-.5*t*t)
        b = a + 2*np.exp(-.5*t*t)*np.sinh(.5*t*clipped)**2
        smooth = max(smooth, b.sum(axis=1).max()/(np.sqrt(2*q)*np.sinh(.5*t*t)))
    smooth = root*(smooth-root-logp**(-.25))
    return np.array([max(coherence, top, hc, smooth, energy), largest, quadratic])


def reference(n, p, *, rng, draws=999):
    """Independent null scores for a fixed pair of dimensions."""
    if not isinstance(draws, (int, np.integer)) or draws < 1:
        raise ValueError("draws must be a positive integer")
    return np.array([scores(rng.standard_normal((n, p))) for _ in range(draws)])


def pvalue(x, *, rng, draws=999):
    """Plus-one reference rank under a Gaussian null of independent columns."""
    observed = scores(x)[0]
    ref = reference(*np.shape(x), rng=rng, draws=draws)
    return (1+np.count_nonzero(ref[:, 0] >= observed))/(1+draws)


def signflip_pvalue(x, *, rng, draws=999):
    """Conditional plus-one rank under arbitrary entrywise sign invariance.

    The statistic uses uncentered correlations. Use nonzero columns only.
    """
    if not isinstance(draws, (int, np.integer)) or draws < 1:
        raise ValueError("draws must be a positive integer")
    x = np.asarray(x, dtype=float)
    observed = scores(x)[0]
    hits = 0
    for _ in range(draws):
        signs = 2*rng.integers(0, 2, size=x.shape, dtype=np.int8)-1
        hits += int(scores(x*signs)[0] >= observed)
    return (1+hits)/(1+draws)
