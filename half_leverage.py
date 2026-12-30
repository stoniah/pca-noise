"""Design weights and Gaussian null ranks for half-certificate.md.

Small dense problems. The reported matrix diagnostics are floating point.
Set the design, iteration budget and rank tolerance before observing data.
"""
import numpy as np


def _basis(u):
    u = np.asarray(u, dtype=float)
    if (u.ndim != 2 or not (1 <= u.shape[1] <= len(u))
            or not np.isfinite(u).all() or np.any(np.max(abs(u), axis=1) == 0)
            or not np.allclose(u.T @ u, np.eye(u.shape[1]), rtol=0., atol=1e-10)):
        raise ValueError("use orthonormal columns and remove zero rows")
    return u


def _sym(a):
    return (a+a.swapaxes(-1, -2))/2


def _payoff(h, b):
    return (h.swapaxes(-1, -2) @ b @ h).sum(axis=0)


def fit(u, *, steps=150, rank_tol=1e-12):
    """Return capped PSD weights and diagnostics. See (4)-(7) of the audit."""
    u = _basis(u)
    if not (isinstance(steps, int) and steps >= 1 and 0 <= rank_tol < 1):
        raise ValueError("check steps and rank tolerance")
    n = len(u)
    ell, cap = np.log2(2*n), n**.4
    p = u @ u.T
    a = p**2
    d = np.diag(np.maximum(1-2*p.diagonal(), 0.))
    t = min(.5, np.sqrt(n**.6*ell/max(1., np.trace(d))))
    goal = (2*t*(1-t)*a-t*t*d)/ell
    g = a+t*d
    eps = t/(4*ell)
    h = u.T[None, :, :]*p[:, None, :]
    lam, v = np.linalg.eigh(g)
    keep = lam > lam[-1]*rank_tol
    whiten = v[:, keep]/np.sqrt(lam[keep])
    w = h @ whiten
    target = _sym(whiten.T @ goal @ whiten)
    b = np.zeros((n, u.shape[1], u.shape[1]))
    for j in range(steps):
        val, vec = np.linalg.eigh(_sym(target-_payoff(w, b)))
        if val[-1] <= eps:
            break
        residual = (vec*np.maximum(val, 0.)) @ vec.T
        top = np.linalg.eigh(_sym(w @ residual @ w.swapaxes(1, 2)))[1][:, :, -1:]
        b += (2/(j+2))*(top @ top.swapaxes(1, 2)-b)
    residual = np.linalg.eigvalsh(_sym(target-_payoff(w, b)))[-1]
    # Check all directions in the original coordinates, including discarded ones.
    violation = np.linalg.eigvalsh(_sym(goal-eps*g-_payoff(h, b)))[-1]
    eig, rot = np.linalg.eigh(_sym(b.sum(axis=0)))
    proj = rot[:, eig <= cap] @ rot[:, eig <= cap].T
    weights = _sym(proj @ b @ proj)
    return weights, dict(rank=int(keep.sum()), discarded=int((~keep).sum()),
                         t=float(t), tolerance=float(eps), residual=float(residual),
                         violation=max(0., float(violation)), clipped=int((eig > cap).sum()),
                         max_load=float(np.linalg.eigvalsh(weights.sum(axis=0))[-1]))


def _prepare(u, weights):
    u = _basis(u)
    n, r = u.shape
    b = np.asarray(weights, dtype=float)
    if b.shape != (n, r, r) or not np.isfinite(b).all():
        raise ValueError("check weight dimensions and values")
    c, v = np.linalg.eigh(_sym(b))
    if c.min() < -1e-9:
        raise ValueError("need PSD weights")
    c = np.maximum(c, 0)
    aw = np.einsum("ki,kij->kj", u, v)
    h = np.sum(u**2, axis=1)[:, None]
    return u, c, v, aw, h, n**.1


def _evaluate(x, prepared):
    u, c, v, aw, h, gamma = prepared
    x = np.asarray(x, dtype=float)
    if x.ndim not in (1, 2) or x.shape[-1] != u.shape[1]:
        raise ValueError("check measurement dimensions")
    scale = np.linalg.norm(x, axis=-1, keepdims=True)/np.sqrt(u.shape[1])
    if not np.all((scale > 0) & np.isfinite(scale)):
        raise ValueError("need finite positive observed norms")
    z = x/scale
    a = (z @ u.T)[..., :, None]
    w = np.einsum("...i,kij->...kj", z, v)
    pure = gamma*(a**4-6*h*a**2+3*h*h)+(w**4-6*w**2+3)/gamma
    mixed = (a*a-h)*(w*w-1)-4*aw*a*w+2*aw**2
    return np.sum(c*(pure+mixed), axis=(-1, -2))


def score(x, u, weights):
    """Q(estimated scale) divided by estimated scale squared, row by row."""
    return _evaluate(x, _prepare(u, weights))


def pvalue(x, u, weights, *, rng, draws=999):
    """Plus-one upper rank using independent standard Gaussian references."""
    if not isinstance(draws, (int, np.integer)) or draws < 1:
        raise ValueError("draws must be a positive integer")
    prepared = _prepare(u, weights)
    target = _evaluate(x, prepared)
    ref = np.empty(draws)
    for start in range(0, draws, 32):
        stop = min(start+32, draws)
        ref[start:stop] = _evaluate(rng.normal(size=(stop-start, np.shape(x)[-1])), prepared)
    return (1+draws-np.searchsorted(np.sort(ref), target, side="left"))/(1+draws)
