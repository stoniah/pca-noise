"""Identify the dominant loading or return a two-index list, under the hub.md model."""
from math import log, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import log_ndtr, ndtr

from hub import _constants


def _row_scores(x):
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
    q, logp, root, _, grid, levels, expected, denom = _constants(n, p)
    threshold = root**2+2*np.log(logp)
    quadratic = ((z*z).sum(axis=1)-q)/np.sqrt(2*q)
    excess = np.maximum(0., z*z-threshold).sum(axis=1)
    clipped = np.minimum(z, 8*np.sqrt(logp))
    smooth = ((clipped*clipped).sum(axis=1)-q)/np.sqrt(2*q)
    for t in grid:
        # Count q off-diagonal terms, keeping the diagonal out of the constant.
        num = q*np.expm1(-.5*t*t)+2*np.exp(-.5*t*t)*(np.sinh(.5*t*clipped)**2).sum(axis=1)
        smooth = np.maximum(smooth, num/(np.sqrt(2*q)*np.sinh(.5*t*t)))
    counts = np.zeros(p)
    for level, mu, bound in zip(levels, expected, denom):
        if level**2 >= 2*np.sqrt(logp):
            counts = np.maximum(counts, ((z > level).sum(axis=1)-mu)/bound)
    return z, quadratic, smooth, counts, excess


def nominate(x, *, rng):
    """Return two distinct zero-based indices, best guess first, and a branch label.

    There is no test of factor existence here. rng supplies an independent
    threshold and fair randomization between ambiguous candidates.
    """
    z, quadratic, smooth, counts, excess = _row_scores(x)
    logp = np.log(len(z))
    root = np.sqrt(2*logp)
    cutoff = root+logp**(-.25)
    if z.max() > rng.uniform(3., 4.)*root:
        i, j = np.unravel_index(np.argmax(z), z.shape)
        if rng.random() < .5:
            i, j = j, i
        return (int(i), int(j)), "pair"
    if quadratic.max() > cutoff:
        values, label = quadratic, "quadratic"
    elif smooth.max() > cutoff:
        values, label = smooth, "cosh"
    elif counts.max() > 1:
        values, label = counts, "counts"
    elif excess.max() > 0:
        values, label = excess, "excess"
    else:
        values, label = quadratic, "fallback"
    i, j = np.argsort(-values, kind="stable")[:2]
    if label == "excess" and values[i]-values[j] <= sqrt(root) and rng.random() < .5:
        i, j = j, i
    return (int(i), int(j)), label


def two_leaf_success(c, y):
    """Limiting success in the critical two-leaf family, for moderate c and y."""
    def f(z):
        return np.exp(-z*z/2)*ndtr((sqrt(3)*c+z)/sqrt(2))/sqrt(2*np.pi)
    return (quad(f, y, np.inf, epsabs=2e-13)[0]
            + .5*ndtr(y)*ndtr((sqrt(3)*c+y)/sqrt(2)))


def two_leaf_optimum(c):
    """Return least favorable offset y and limiting minimax success for k=2."""
    if not np.isfinite(c) or abs(c) > 5:
        raise ValueError("numerical comparison is intended for |c| <= 5")
    def eq(y):
        g = (sqrt(3)*c+y)/sqrt(2)
        return log_ndtr(y)+y*y/2-.5*log(2)-log_ndtr(g)-g*g/2
    y = brentq(eq, -40, 40)
    return y, two_leaf_success(c, y)


def excess_moments(b, a):
    """Mean, variance and derivative of E[((Z+a)^2-b^2)_+] at practical scales."""
    if not (0 < b <= 80 and 0 <= a <= 160):
        raise ValueError("use 0 < b <= 80 and 0 <= a <= 160")
    def phi(y):
        return np.exp(-.5*y*y)/sqrt(2*np.pi)
    # Integrate in the centered normal coordinate, separately on both tails.
    def raw(power):
        def tail(h):
            lower = max(-40., b-h)
            if lower >= 40:
                return 0.
            return quad(lambda z: ((z+h-b)*(z+h+b))**power*phi(z),
                        lower, 40., epsabs=1e-14, epsrel=1e-12)[0]
        return tail(a)+tail(-a)
    m = raw(1)
    var = raw(2)-m*m
    deriv = 2*(a*(ndtr(a-b)+ndtr(-a-b))+phi(b-a)-phi(b+a))
    return m, var, deriv


def growing_window(p, k):
    """Center and width in R for the growing-support theorem in hub-window.md."""
    if not (3 <= p and 1 <= k < p):
        raise ValueError("need 3 <= p and 1 <= k < p")
    b = sqrt(2*log(p))
    a = brentq(lambda z: k*excess_moments(b, z)[0]-b*b, 0., 2*b)
    _, v, derivative = excess_moments(b, a)
    return sqrt(k)*a, sqrt(v)/derivative
