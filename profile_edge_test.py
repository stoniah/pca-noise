"""Numerical comparison with the variational free edge in edge-profile-prior.md."""
import numpy as np

from edge_signs import correlation_terms, edge


def squared_edge(s):
    """Report the dual value once squared primal and dual nearly agree."""
    n, p = s.shape
    a, b = np.full(n, .5/n), np.full(p, .5/p)
    for _ in range(5000):
        u, v = np.sqrt(a / (s @ b)), np.sqrt(b / (s.T @ a))
        f, k = 1/u + s @ v, 1/v + s.T @ u
        lower = 2 * (np.sum(a/u) + np.sum(b/v))
        upper = max(f.max(), k.max())
        gap = upper**2 - lower**2
        if gap <= 1e-12:
            assert gap >= -1e-13
            return lower**2, gap
        a, b = a*f, b*k
        norm = a.sum() + b.sum()
        a, b = a/norm, b/norm
    raise AssertionError("primal-dual gap did not close")


def draw(rng, n, p):
    x = rng.standard_normal((n, p))
    w = x*x
    s = w/w.sum(axis=0)
    d = s - 1/n
    b, h = edge(n, p)
    q = np.sqrt(p/n)
    r = d.sum(axis=1)
    m2, m3, m4 = [np.mean(r**k) for k in (2, 3, 4)]
    path = np.sum((d.T @ r)**2)/n
    q4 = b*(1 + m2/q**3 + m3/q**4
            + (m4 + 2*path - (9 + 6/q + 9/q**2)*m2**2/4)/q**5)
    exact, gap = squared_edge(s)
    residual = exact - h*sum(correlation_terms(x))
    single = b/(n*q**3) * ((s*s).sum() - 3*p/(n+2))
    return residual, single, exact - q4, gap


def compare(rng, n, p, trials):
    raw, z, err, gap = np.array([draw(rng, n, p) for _ in range(trials)]).T
    # Slope with intercept and a first-order influence standard error.
    y = raw - raw.mean()
    z -= z.mean()
    slope = (y @ z)/(z @ z)
    influence = (y - slope*z)*z/(z @ z)
    print(f"{n} x {p}: {slope:.3f} ({np.linalg.norm(influence):.3f}), "
          f"{(y-z).std()/z.std():.3f}, {n**3*err.std(ddof=1):.2f}, "
          f"{gap.max():.2g}")


if __name__ == "__main__":
    rng = np.random.default_rng(20261231)
    print("Z slope (SE), relative residual SD, n^3 SD of error, largest squared gap")
    for n, p in [(64, 32), (128, 64), (256, 128), (512, 256), (128, 128), (64, 128)]:
        compare(rng, n, p, 256)
