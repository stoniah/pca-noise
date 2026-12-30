"""Exact polynomial and distribution checks for fourth-match.md."""
from fractions import Fraction as F
from itertools import product
from math import prod, sqrt
from statistics import NormalDist


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def contractions(laws):
    # First three columns of an orthogonal reflection, C = c c^T.
    w = (1, 2, -3, 4)
    u = [[int(i == j)-F(2*a*b, dot(w, w)) for j, b in enumerate(w[:3])]
         for i, a in enumerate(w)]
    cols = list(zip(*u))
    assert all(dot(x, y) == (i == j) for i, x in enumerate(cols)
               for j, y in enumerate(cols))
    c = [F(a, 3) for a in (1, 2, 2)]
    scales = [F(1), F(2, 3), F(5, 4), F(4, 5)]
    n = len(u)
    axis = range(n)
    v = [k*k for k in scales]
    assert all(sum(p for x, p in law) == sum(p*x*x for x, p in law) == 1
               and not sum(p*x for x, p in law) for law in laws)
    m3, m4 = [[sum(p*(x*k)**d for x, p in law) for k, law in zip(scales, laws)]
              for d in (3, 4)]
    # Quadratic form x^T diag(c) x = z^T G z in raw coordinates.
    g = [[sum(a*b*t for a, b, t in zip(row, col, c)) for col in u] for row in u]
    # Collect cubic-linear terms by direct ordered multiplication.
    linear = [F(0)]*n
    for i, j, k, l in product(axis, repeat=4):
        term = (i, j, k, l)
        if term.count(i) in (1, 3) and len(set(term)) == 2:
            heavy, light = sorted(set(term), key=term.count, reverse=True)
            linear[light] += g[i][j]*g[k][l]*m3[heavy]
    f = [[a*b*g[i][i] for a, b in zip(row, c)] for i, row in enumerate(u)]
    assert linear == [4*sum(m3[i]*dot(row, f[i]) for i in axis if i != j)
                      for j, row in enumerate(u)]
    assert any(linear)
    sigma = [[sum(a*b*t for a, b, t in zip(x, y, v)) for y in cols] for x in cols]
    lam = sum(row[i] for i, row in enumerate(sigma))/len(c)
    s = [[a-lam*(i == j) for j, a in enumerate(row)] for i, row in enumerate(sigma)]
    signal = sum(c[i]*row[i] for i, row in enumerate(s))**2
    signal += 2*sum(c[i]*c[j]*a*a for i, row in enumerate(s) for j, a in enumerate(row))
    bias = sum((m4[i]-3*v[i]**2)*g[i][i]**2 for i in axis)
    exact = F(0)
    for combination in product(*laws):
        z = [a*k for (a, p), k in zip(combination, scales)]
        q = [dot(z, col)**2-lam for col in cols]
        val = dot(c, q)**2-4*lam*dot([a*a for a in c], q)-2*lam**2
        exact += prod(p for x, p in combination)*val
    assert exact == signal+bias
    return bias


def mixture():
    # Prior on raw scales 4/5 and 6/5, latent signs are independent.
    atoms = [(0, F(2, 3)), (1, F(1, 6)), (-1, F(1, 6))]
    rows = (F(4, 5), F(6, 5))
    # Store values divided by sqrt(3).
    def law(scale):
        return {scale*x: p for x, p in atoms}

    null = {x: sum(law(s).get(x, 0) for s in rows)/2 for x in set().union(*map(law, rows))}
    v0 = sum(s*s for s in rows)/2
    h = rows[1]**2-v0
    assert 3*sum(x*x*p for x, p in null.items()) == v0
    assert 9*sum(x**4*p for x, p in null.items())-3*v0*v0 == 3*h*h
    assert 81*sum(x**8*p for x, p in null.items()) <= 105*v0**4
    for obs in product(null, repeat=3):
        alt = sum(prod(law(s).get(x, 0) for x, s in zip(obs, profile))
                  for profile in product(rows, repeat=3))/8
        assert alt == prod(null[x] for x in obs)


def calibration():
    y = [F(4, 5)]*50 + [F(11)]
    m1, m2, m3, m4 = [sum(x**k for x in y)/len(y) for k in range(1, 5)]
    assert (m1, m2, m4) == (1, 3, F("287.48"))
    variance = m4-12*m3+36*m2-(m2-6*m1)**2
    assert variance == F("67.28")
    normal = NormalDist()
    size = normal.cdf(-normal.inv_cdf(.95)*sqrt(24/variance))
    assert abs(size-.16295056) < 1e-8
    print("Limiting Gaussian-reference size:", size)


def numerical():
    """Optional conditional size by binomial summation at a simulated cutoff."""
    import numpy as np
    from scipy.stats import binom
    from pair_sphericity import score

    rng = np.random.default_rng(4137)
    for r in (128, 512, 2048):
        ref = []
        for start in range(0, 19999, 200):
            x = rng.standard_normal((min(200, 19999-start), r))
            y = x*x
            batch = sqrt(r)*((y*y).mean(axis=1)/y.mean(axis=1)**2-3)
            if not start:
                np.testing.assert_allclose(batch[:3], score(x[:3], np.eye(r)/sqrt(r)),
                                           atol=1e-12)
            ref.extend(batch)
        # Plus-one upper 5% rank. At most 999 references may reach the score.
        cutoff = sorted(ref)[-1000]
        k = np.arange(r+1)
        y1 = .8+(11-.8)*k/r
        y2 = .8**2+(121-.8**2)*k/r
        reject = sqrt(r)*(y2/y1**2-3) > cutoff
        print(r, cutoff, binom.pmf(k[reject], r, 1/51).sum())


if __name__ == "__main__":
    skew = [(-1, F(1, 3)), (0, F(1, 2)), (2, F(1, 6))]
    mirror = [(-x, p) for x, p in skew]
    signs = [(-1, F(1, 2)), (1, F(1, 2))]
    assert not contractions([skew, mirror, skew, skew])
    assert contractions([signs, mirror, skew, signs]) < 0
    mixture()
    print("Two skew contractions and 125 mixture probabilities passed")
    calibration()
