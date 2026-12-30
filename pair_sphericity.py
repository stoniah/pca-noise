"""A Gaussian sphericity test with one residual vector. See pair-sphericity.md.

Inputs to score and pvalue are in residual basis coordinates (U.T @ y).
Choose the weights using the known design only. Dense, for modest rank.
"""
import numpy as np


def positive_part(a):
    s, v = np.linalg.eigh(a)
    return (v*np.maximum(s, 0.)) @ v.T


def _project(x, box, mass):
    # Euclidean projection onto a box intersected with a mass lower bound.
    clipped = np.clip(x, 0, box)
    if clipped.sum() >= mass:
        return clipped
    low, high = 0., np.max(box-x)
    for _ in range(60):
        mid = (low+high)/2
        if np.clip(x+mid, 0, box).sum() < mass:
            low = mid
        else:
            high = mid
    return np.clip(x+high, 0, box)


def _minimum(c, box, mass):
    # Sorting ordered entries gives the same optimum as enforcing symmetry.
    idx = np.argsort(c.ravel())
    price = c.ravel()[idx]
    cap = box.ravel()[idx]
    spent = np.cumsum(cap)-cap
    return float(price @ np.where(price < 0, cap, np.clip(mass-spent, 0, cap)))


def design_weight(u, mass, *, width=1., steps=150, tolerance=1e-6):
    """Return PSD weight, worst linear value and upper bound, in floating point.

    mass is the target lower bound on squared Frobenius distance r*H.
    width is the variance interval width b-a. A wide gap between the last two
    outputs means the optimizer has not certified near-optimality.
    """
    u = np.asarray(u, dtype=float)
    if u.ndim != 2 or not (1 <= u.shape[1] <= len(u)) or not np.isfinite(u).all():
        raise ValueError("need a finite n by r basis")
    if not np.allclose(u.T @ u, np.eye(u.shape[1]), rtol=1e-10, atol=1e-10):
        raise ValueError("basis columns must be orthonormal")
    if not (0 < width < float("inf") and isinstance(steps, int) and steps > 0
            and 0 <= tolerance < 1):
        raise ValueError("check width, steps and tolerance")
    box = (width*(np.abs(u).T @ np.abs(u)))**2
    if not 0 < mass <= box.sum():
        raise ValueError("mass must be positive and within the box capacity")
    w = _project(np.zeros_like(box), box, mass)
    best = None
    upper = float("inf")
    for _ in range(steps):
        p = positive_part(w)
        p = (p+p.T)/2
        norm = np.linalg.norm(p)
        if not 0 < norm < float("inf"):
            raise ArithmeticError("invalid positive-part norm")
        c = p/norm
        lower = _minimum(c, box, mass)
        if best is None or lower > best[1]:
            best = c, lower
        upper = min(upper, norm)
        if best[1] >= (1-tolerance)*upper:
            break
        w = _project(w-p, box, mass)
    return best[0], best[1], upper


def score(x, c):
    """Quartic statistic divided by the square of the observed mean energy."""
    x = np.asarray(x, dtype=float)
    c = np.asarray(c, dtype=float)
    if (x.ndim not in (1, 2) or not x.size or c.shape != (x.shape[-1],)*2
            or not np.isfinite(x).all() or not np.isfinite(c).all()):
        raise ValueError("expected finite vectors and a matching weight")
    scale = np.mean(x*x, axis=-1, keepdims=True)
    z = np.divide(x*x, scale, out=np.ones_like(x), where=scale > 0)-1
    return np.sum((z @ c)*z, axis=-1)-4*(z @ np.diag(c))-2*np.trace(c)


def pvalue(x, c, *, rng, draws=999):
    """Plus-one Monte Carlo rank for a prechosen weight under spherical Gaussian noise."""
    if not isinstance(draws, (int, np.integer)) or draws < 1:
        raise ValueError("draws must be a positive integer")
    target = score(x, c)
    ref = score(rng.normal(size=(draws, np.shape(x)[-1])), c)
    return (1+draws-np.searchsorted(np.sort(ref), target, side="left"))/(1+draws)
