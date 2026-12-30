"""Numerical stress tests for folded-audit.md and product-risk.md (not enclosures)."""

from math import exp, pi, sqrt

import numpy as np
from scipy.special import ndtr, roots_hermitenorm, roots_legendre


def pair_scaled(n, h, order, end):
    """n times TV minus the corrected Gaussian comparison, via the overlap."""
    q = h / sqrt(n)
    v = q*q*(1 - 4*q)
    x, w = roots_hermitenorm(order)
    x, w = x[order//2:], w[order//2:]
    w /= w.sum()
    i, j = np.triu_indices(len(x))
    prob = w[i]*w[j]*np.where(i == j, 1, 2)
    a = sqrt(q)*x[i]*x[j]/(1-q)
    ll = (-0.5*np.log1p(-q) - 0.5*q*(x[i]**2+x[j]**2)/(1-q)
          + np.log1p(2*np.sinh(0.5*a)**2))
    t, wt = roots_legendre(120)
    t = (1 + t)*end/(2*h)
    wt *= end/(2*h)
    z = 0.5 + 1j*t
    # Center at the known constant term, then take log without rounding 1+w.
    delta = np.expm1(np.outer(z, ll)) @ prob
    real = 0.5*n*np.log1p(2*delta.real + abs(delta)**2)
    imag = n*np.arctan2(delta.imag, 1 + delta.real)
    b = 0.25 + t*t
    return n/pi * (wt @ ((np.exp(-0.5*n*v*b) - np.exp(real)*np.cos(imag))/b))


def coin(m, e):
    """Distribution of a count of m Bernoulli draws with log odds e."""
    # Adjacent probabilities about the central count, in log scale.
    j = np.arange(1, m+1, dtype=float)
    logp = np.r_[0., np.cumsum(np.log((m+1-j)/j) + e)]
    p = np.exp(logp-logp.max())
    p /= p.sum()
    return p


def prior_error(p, q, a, third):
    """Compare weighted risks on a grid, including all nondegenerate tie priors."""
    ties = q[(p > 0) & (q > 0)]/(p+q)[(p > 0) & (q > 0)]
    r = np.r_[np.linspace(0.0001, 0.9999, 10001), ties]
    r = r[(r > 0) & (r < 1)]
    theta = np.log(r) - np.log1p(-r)
    # P wins for q/(p+q) < r. Avoid a large prior-by-count matrix.
    positive = p+q > 0
    p, q = p[positive], q[positive]
    cut = q/(p+q)
    order = np.argsort(cut)
    k = np.searchsorted(cut[order], r)
    q_left = np.r_[0., np.cumsum(q[order])]
    p_right = np.r_[np.cumsum(p[order][::-1])[::-1], 0.]
    observed = r*p_right[k] + (1-r)*q_left[k]
    s = sqrt(a)
    gaussian = r*ndtr(-s-theta/(2*s)) + (1-r)*ndtr(-s+theta/(2*s))
    skew = (np.sqrt(r*(1-r))*exp(-a/2)*third*theta/(3*a)
            * np.exp(-theta**2/(8*a))/sqrt(8*pi*a))
    return max(abs(observed-gaussian)), max(abs(observed-gaussian-skew))


def unequal(n):
    """Two equal-sized groups of complementary coins with unequal log odds."""
    m, e = n//2, 1/sqrt(n)
    p1 = coin(m, e)
    p2 = np.zeros(2*m + 1)
    p2[::2] = coin(m, 2*e)
    p = np.convolve(p1, p2)
    a = m*(np.tanh(e/2)**2 + np.tanh(e)**2)
    return prior_error(p, p[::-1], a, 0.)[0]


def asymmetric(n):
    """Equal-prior contrast values 2d,-d with masses 1/3,2/3."""
    d = 0.5/sqrt(n)
    p, q = (1+2*d)/3, (1-2*d)/3
    return prior_error(coin(n, np.log(p/(1-p))), coin(n, np.log(q/(1-q))),
                       2*n*d*d, 2*n*d**3)


if __name__ == "__main__":
    for h in (0.25, 0.5, 1.):
        limit = exp(-h*h/8)/sqrt(2*pi)*h*(4523*h*h/144 - 79/12)
        print(f"h={h}  predicted limit {limit:.8f}")
        for n in (2**12, 2**16, 2**20, 2**24):
            lo = pair_scaled(n, h, 64, 12.)
            hi = pair_scaled(n, h, 96, 16.)
            print(f"{n:9}  {hi: .8f}  stability {abs(hi-lo):.2e}")
    print("n, n x unequal error, sqrt(n) x asymmetric error, n x corrected error")
    for n in (64, 256, 1024, 4096):
        raw, updated = asymmetric(n)
        print(f"{n:5}  {n*unequal(n):.7f}  {sqrt(n)*raw:.7f}  {n*updated:.7f}")
