"""Exact checks with standard Python and optional numerical checks with NumPy/SciPy."""
from fractions import Fraction as F
from itertools import product
from math import sqrt


def exact():
    # Normalized pole residual for dyadic intervals, computed with rational arithmetic.
    count = 0
    for root_n in (1, 2, 5, 16, 57, 128):
        v = F(7, 3)
        h = v/root_n
        low = F(0)
        while low <= v:
            high = min(v, h if not low else 2*low)
            mid = v-(high+low)/2
            for j, r, k in product(range(9), (1, 2, 7), (1, 2, 5)):
                t = v-(low+(high-low)*j/8)
                q = v+h*r
                z = (t-mid)/(q-mid)
                assert abs(z) <= F(1, 3)
                f = q*t/(q-t)
                poly = q*t/(q-mid)*sum(z**i for i in range(2*k-1))
                assert f-poly == f*z**(2*k-1)
                assert abs(f-poly) <= f*F(1, 3)**(2*k-1)
                count += 1
            low = h if not low else 2*low
    # Conditional mean and covariance from the original Gaussian two-dimensional block.
    for theta, delta in product((F(1, 8), F(1), F(5)), (F(0), F(1, 100), F(1, 3))):
        s = 1+theta*(1-delta)
        cross_sq = theta**2*delta*(1-delta)
        assert 1+theta*delta-cross_sq/s == 1+theta*delta/s
    # Second moments from the inverse of the two-variable quadratic form.
    # Integrate auxiliary normal locations with unequal variance coefficients.
    for b, r in product((F(1, 9), F(1, 3)), (F(-1), F(-1, 4), F(0), F(1, 3), F(1))):
        determinant = 1-b*b*r*r
        exponent = r + b*r*r*(1+b*r)/determinant
        assert exponent == r/(1-b*r)
    print(f"{count} exact kernel checks, Gaussian conditioning and mixture identities passed")


def numerical():
    import numpy as np
    from scipy.optimize import brentq
    from numpy.polynomial.hermite_e import hermegauss
    from dpa import (_bidiagonal, _crossings, compress, conditional_pvalue,
                     critical_shift, edge, isolated_cutoff, quantile_edge, star_statistic)

    rng = np.random.default_rng(815967)
    close = np.testing.assert_allclose
    # Independent negative Stieltjes coordinate and derivative solve.
    worst = 0.
    for i in range(120):
        n = int(rng.integers(10, 10000))
        p = int(rng.integers(50, 1800))
        v = 10.**rng.uniform(-5, 5)
        t = v*(1-rng.uniform(size=p)**(1+i % 12))
        t[::37] = 0
        t[:1+i % 5] = v
        b, pole = edge(t, n)
        z = t/v
        fun = lambda m: 1/m**2 - np.sum((z/(1+z*m))**2)/n
        m = brentq(fun, -1+1e-10, -1e-10, xtol=1e-14)
        close([pole, b], [-v/m, v*(-1/m+np.sum(z/(1+z*m))/n)], rtol=2e-12)
        for k in (1, 2, 4, 8):
            nodes, w = compress(t, n, k)
            assert len(nodes) <= 1+k*(2+int(np.log2(sqrt(n))))
            assert nodes.max() == v and w.min() > 0
            for power in range(2*k):
                close(w @ (nodes/v)**power, sum((t/v)**power), rtol=2e-12)
            b2, pole2 = edge(nodes, n, w)
            e = 3.**(1-2*k)
            assert (1-e)/(1+e)-1e-13 <= b2/b <= 1+1e-13
            assert pole2-v >= v/sqrt(n)-1e-12*v
            if k == 8:
                worst = max(worst, abs(b2/b-1))
    print("480 compressed edges and polynomial moments passed, max relative error at k=8:", worst)
    for n, p in ((10, 1), (64, 64), (29, 136)):
        close(edge([4.]*p, n)[0], 4*(1+sqrt(p/n))**2)
    assert edge([0.]*4, 3) == (0., 0.)
    close(quantile_edge([3.]+[1.]*999, 1000), 4.)
    close(critical_shift(0), 3/2**(2/3))
    close(critical_shift(-1e15), 1e30)
    close(critical_shift(1e15)*1e15, 1.)
    assert conditional_pvalue(3, 2, 0., 2., 2., rng=rng) == 1.
    # Enormous n via a two-atom representation. Use only one spike.
    for n in (10**6, 10**9, 10**12):
        m = (n/4)**(1/3)
        for w in (-1., 0., 1., 4.):
            spike = 2.-w/m
            b = edge([1., spike], n, [n-1, 1])[0]
            assert abs((b-4)*m*m-critical_shift(w)) < 14/m
        b = edge([1., 3.], n, [n-1, 1])[0]
        assert abs(sqrt(n)*(b-4.5)-6*sqrt(.75)) < 30/sqrt(n)
    print("White, critical and isolated edges passed")
    t = np.array([3.]+[1.]*300)
    close(isolated_cutoff(5*t, 300), 5*isolated_cutoff(t, 300))
    x = rng.standard_normal((17, 25))
    close(star_statistic(x), star_statistic(x*np.exp(rng.normal(size=25))))
    close(star_statistic(x), sum(17*(x[:, 0] @ y)**2/
          ((x[:, 0] @ x[:, 0])*(y @ y)) for y in x.T[1:]))
    for n, q in ((2, 1), (6, 3), (6, 6), (4, 9)):
        diag, low = _bidiagonal(n, q, 250, rng)
        s, energy = 2.8, float(q)
        eigenvalues = []
        for d, l in zip(diag.T, low.T):
            mat = np.diag(np.sqrt(d))+np.diag(np.sqrt(l), -1)
            gram = mat @ mat.T
            gram *= energy/np.trace(gram)
            gram[0, 0] += s
            eigenvalues.append(np.linalg.eigvalsh(gram)[-1])
        for cutoff in np.linspace(s, s+energy, 17):
            np.testing.assert_array_equal(_crossings(diag, low, s, energy, cutoff),
                                          np.array(eigenvalues) >= cutoff)
        out = conditional_pvalue(n, q+1, s, energy, 3., rng=rng, draws=2049)
        assert 0 < out <= 1
    print("17,000 conditional tridiagonal comparisons and scale checks passed")
    # Integrate the auxiliary likelihood cross product independently.
    g, prob = hermegauss(32)
    prob /= prob.sum()
    for b, r, mu in product((.1, .32), (-.8, -.2, .4, 1.), (0., .75, 1.6)):
        a = mu+sqrt(b)*g
        value = prob @ np.exp(r*np.outer(a, a)) @ prob
        close(value, np.exp(mu**2*r/(1-b*r))/sqrt(1-b*b*r*r), rtol=1e-12)
        close(prob @ np.exp(r*mu*a), np.exp(mu**2*r+.5*b*mu**2*r**2), rtol=1e-12)
    print("48 auxiliary mixture integrals passed")


if __name__ == "__main__":
    exact()
