"""Combinatorial checks for hub identification. numerical() needs NumPy and SciPy."""
from itertools import combinations, product
from math import exp, log, pi, sqrt


def exact():
    count = 0
    for k in range(1, 6):
        for scores in product(range(6), repeat=k):
            for threshold in (1, 2, 3):
                excess = sum(max(0, s-threshold) for s in scores)
                violations = [sum(sub) > (a+1)*threshold for a in range(1, k+1)
                              for sub in combinations(scores, a)]
                assert (excess > threshold) == any(violations)
                if excess > 2:
                    assert sum(max(0, s-threshold) >= excess-1 for s in scores) <= 1
                count += 1
    print(count, "subset truncations and competing-leaf bounds checked")


def numerical():
    import numpy as np
    from scipy.integrate import quad
    from scipy.special import ndtr
    from scipy.stats import ncx2
    from hub_id import (_row_scores, excess_moments, growing_window, nominate,
                        two_leaf_optimum, two_leaf_success)

    # Condition on the major edge instead of the secondary observation.
    def phi(x):
        return exp(-x*x/2)/sqrt(2*pi)
    for c in np.linspace(-1, 1, 9):
        y, prob = two_leaf_optimum(c)
        assert prob <= min(.5, ndtr(c))+1e-12
        if c == 0:
            assert abs(prob-.4544317820082) < 1e-12
        for z in np.r_[np.linspace(-3, 3, 13), y]:
            a = sqrt(3)*c
            t = -(a+z)/sqrt(2)
            v = quad(lambda x: phi(x)*ndtr(sqrt(2)*x+a), -np.inf, t,
                     epsabs=1e-13)[0]+ndtr(-t)*(1-.5*ndtr(z))
            assert abs(two_leaf_success(c, z)-v) < 1e-10
            assert v >= prob-1e-10

    # Integrate the noncentral chi-square survival function, including variance.
    for p in (25, 1000, 10000000):
        for k in (2, 8, 20):
            center, width = growing_window(p, k)
            a, b = center/sqrt(k), sqrt(2*log(p))
            m, v, d = excess_moments(b, a)
            law = ncx2(1, a*a)
            for power, target in [(1, m), (2, m*m+v)]:
                result = quad(lambda s: power*s**(power-1)*law.sf(b*b+s),
                              0, np.inf, epsabs=1e-11)[0]
                assert abs(result-target) < 1e-8
            eps = 1e-5
            fd = (excess_moments(b, a+eps)[0]-excess_moments(b, a-eps)[0])/(2*eps)
            assert abs(fd-d) < 1e-7 and abs(m*k-b*b) < 1e-8
            assert abs(width*fd-sqrt(v)) < 1e-6

    # Direct integration over one observation checks the pair pooling order.
    def cdf(x, y, t, z):
        cap = sqrt(t+z)
        def integrate(u):
            r = sqrt(max(0., t+z-max(0., u*u-t)))
            return phi(u-x)*(ndtr(r-y)-ndtr(-r-y))
        return quad(integrate, -cap, cap, points=[-sqrt(t), sqrt(t)])[0]
    for r, b, z in product([1., 3., 6.], [1., 4., 9.], [0., 1., 5.]):
        values = [cdf(r*np.cos(a), r*np.sin(a), b, z)
                  for a in np.linspace(0, pi/4, 9)]
        assert min(np.diff(values)) >= -1e-10

    rng = np.random.default_rng(411)
    for trial in range(30):
        x = rng.normal(size=(192, 16))
        if trial % 3:
            x[:, 2] += x[:, 0]*(.4 if trial % 3 == 1 else 4)
        scores = _row_scores(x)
        perm = rng.permutation(16)
        alt = x[:, perm]*rng.choice([-1., 1.], 16)*np.exp(rng.normal(size=16))
        changed = _row_scores(alt)
        for before, after in zip(scores[1:], changed[1:]):
            np.testing.assert_allclose(before[perm], after, atol=1e-10)
        pair, label = nominate(x, rng=np.random.default_rng(trial))
        other, branch = nominate(alt, rng=np.random.default_rng(trial))
        assert label == branch and len(set(pair)) == 2
        # The random order of a tied pair can depend on the input index order.
        assert set(pair) == set(perm[list(other)])
        if trial % 3 == 2:
            assert label == "pair" and set(pair) == {0, 2}
        z = np.sqrt(len(x))*np.abs(np.corrcoef(np.vstack((x, -x)), rowvar=False))
        np.fill_diagonal(z, 0)
        t = 2*log(16)+2*log(log(16))
        np.testing.assert_allclose(scores[-1], np.maximum(z*z-t, 0).sum(axis=1),
                                   atol=1e-10)
    print("126 two-leaf integrals, 9 windows, 27 angular orders and 30 selectors checked")


if __name__ == "__main__":
    exact()
