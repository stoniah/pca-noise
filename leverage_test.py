"""Residual quartic for a single Gaussian observation. See leverage-test.md.

Supply basis coordinates x and the orthonormal basis U. All tuning uses only
the design. The direct option avoids constructing a dense n by n matrix.
"""
import numpy as np


def _frame(u):
    u = np.asarray(u, dtype=float)
    if (u.ndim != 2 or not (1 <= u.shape[1] <= len(u))
            or not np.isfinite(u).all()
            or not np.allclose(u.T @ u, np.eye(u.shape[1]), rtol=1e-10, atol=1e-11)):
        raise ValueError("basis must have orthonormal columns")
    lengths = np.linalg.norm(u, axis=1)
    if np.any((lengths == 0) & np.any(u != 0, axis=1)):
        raise ValueError("row norm underflow")
    keep = lengths > 0
    h = np.minimum(lengths[keep]**2, 1.)
    if len(h) == u.shape[1]:
        h.fill(1.)  # A square orthogonal block has no leverage deficit.
    return keep, u[keep] / lengths[keep, None], h


def _coefficients(unit, h, r, tau, direct):
    if not (0.5 < tau < 1):
        raise ValueError("tau must be strictly between one half and one")
    if direct:
        f = 1-h
    else:
        f = np.ones_like(h)
        high = h > tau
        if high.all():
            f.fill(0.)
        elif high.any():
            # R_ij = h_j * (inner product of normalized rows)^2.
            rows = unit[high]
            system = 2*np.diag(h[high]) - (rows @ rows.T)**2*h[high]
            rhs = (rows @ unit[~high].T)**2 @ h[~high]
            f[high] = np.clip(np.linalg.solve(system, rhs), 0., 1.)
    a = f**(2/3)
    norm = np.linalg.norm(np.sqrt(h)*a)
    g = np.full_like(h, 1/np.sqrt(r))
    if norm:
        g += a/norm
    return g


def weights(u, *, tau=2/3, direct=False):
    """The weights g of equation (3), with zeros on omitted rows."""
    keep, unit, h = _frame(u)
    g = np.zeros(len(keep))
    g[keep] = _coefficients(unit, h, unit.shape[1], tau, direct)
    return g


def _statistic(x, unit, hg):
    x = np.asarray(x, dtype=float)
    if (x.ndim not in (1, 2) or not x.size or x.shape[-1] != unit.shape[1]
            or not np.isfinite(x).all()):
        raise ValueError("expected one finite basis vector or a batch of vectors")
    scale = np.max(np.abs(x), axis=-1, keepdims=True)
    y = x / np.where(scale > 0, scale, 1.)
    energy = np.mean(y*y, axis=-1, keepdims=True)
    z2 = (y @ unit.T)**2 / np.where(energy > 0, energy, 1.)
    out = (z2*(z2-6)+3) @ hg / 3
    return np.where(scale[..., 0] > 0, out, 0.) if x.ndim == 2 else float(out if scale[0] else 0.)


def score(x, u, *, tau=2/3, direct=False):
    """Scale-free score (5) for one vector or batches along the first axis."""
    _, unit, h = _frame(u)
    g = _coefficients(unit, h, unit.shape[1], tau, direct)
    return _statistic(x, unit, h*g)


def pvalue(x, u, *, rng, draws=999, tau=2/3, direct=False, chunk=128):
    """Plus-one rank for a single observation against independent null draws."""
    if np.ndim(x) != 1 or any(not isinstance(n, (int, np.integer)) or n < 1
                              for n in (draws, chunk)):
        raise ValueError("use one vector and positive integer draws and chunk")
    _, unit, h = _frame(u)
    r = unit.shape[1]
    hg = h*_coefficients(unit, h, r, tau, direct)
    observed = _statistic(x, unit, hg)
    hits = 0
    for start in range(0, draws, chunk):
        z = rng.standard_normal((min(chunk, draws-start), r))
        hits += int(np.count_nonzero(_statistic(z, unit, hg) >= observed))
    return (1+hits)/(1+draws)
