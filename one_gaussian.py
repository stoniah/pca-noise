"""One centered Gaussian residual vector, or a normalized replicate difference."""
import numpy as np


def gaussian_moments(basis, y, *, a=.5, b=1.5):
    """Estimate theta and H, and return a proxy for testing sphericity.

    The test proxy targets J in one-gaussian.md. It can be negative.
    y is a vector or a matrix with one independent experiment per **row**.
    """
    u = np.asarray(basis, dtype=float)
    y = np.asarray(y, dtype=float)
    if u.ndim != 2 or not (1 <= u.shape[1] <= u.shape[0]):
        raise ValueError("need a nonempty basis")
    n, r = u.shape
    if not 0 < a < b < float("inf") or not np.allclose(u.T @ u, np.eye(r), atol=1e-10, rtol=1e-10):
        raise ValueError("check variance bounds and basis orthonormality")
    if (y.ndim not in (1, 2) or y.shape[-1] != n or not np.isfinite(y).all()
            or not np.allclose((y @ u) @ u.T, y, atol=1e-8, rtol=1e-9)):
        raise ValueError("expected finite vectors in the supplied space")
    h = (u*u).sum(axis=1)
    keep = h > 0
    q = np.sum(y[..., keep]**4/h[keep], axis=-1)/(3*r)
    scale = np.clip(np.sum(y*y, axis=-1)/r, a, b)
    proxy = q-scale**2
    return np.clip(q, a*a, b*b), np.clip(proxy, 0, (b-a)**2/4), proxy


def cutoff(r, b=1.5, alpha=.05):
    """Conservative critical value for the untruncated proxy."""
    if not (0 < b < float("inf") and 0 < alpha < 1 and r >= 1):
        raise ValueError("check upper variance bound, alpha and rank")
    return b*b*np.sqrt(38/(r*alpha))


def check():
    # Integrate characteristic functions two ways on two-dimensional blocks.
    angles = 2*np.pi*np.arange(3)/3
    u = np.sqrt(2/3)*np.stack([np.cos(angles), np.sin(angles)], axis=1)
    phi = 2*np.pi*np.arange(1024)/1024
    delta = .2
    v = 1+2*delta*np.cos(2*angles-phi[:, None])
    cov = np.einsum("ni,kn,nj->kij", u, v, u)
    scalar = 1+delta*np.cos(phi)
    assert np.allclose(np.linalg.eigvalsh(cov), [1-delta, 1+delta])
    assert np.isclose((cov**2).sum()/len(phi)-2*np.mean(scalar**2), delta**2)
    for x in np.random.default_rng(743).normal(size=(100, 2))*3:
        f = np.exp(-.5*(cov @ x) @ x).mean()
        g = np.exp(-.5*(x @ x)*scalar).mean()
        assert abs(f-g) < 1e-13

    # Seven-point Hermite quadrature integrates all required polynomials.
    nodes, weights = np.polynomial.hermite_e.hermegauss(7)
    weights = np.outer(weights, weights).ravel()/(2*np.pi)
    z = np.stack(np.meshgrid(nodes, nodes), axis=-1).reshape(-1, 2)
    for c in cov[::43]:
        y = z @ np.linalg.cholesky(c).T @ u.T
        _, _, proxy = gaussian_moments(u, y)
        q = proxy+np.clip((y*y).sum(axis=1)/2, .5, 1.5)**2
        a = u @ c @ u.T
        diag = np.diag(a)
        h = (u*u).sum(axis=1)
        mean = np.sum(diag**2/h)/2
        var = ((72*np.outer(diag, diag)*a**2+24*a**4)/np.outer(h, h)).sum()/36
        assert np.isclose(q @ weights, mean)
        assert np.isclose(((q-mean)**2) @ weights, var)
    print("Triangle mixtures, 100 characteristic functions and 24 Gaussian moment checks passed")


if __name__ == "__main__":
    check()
