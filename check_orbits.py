"""Exact checks for orbit-proof.md. Call numerical() for SciPy checks and simulations."""
from fractions import Fraction as F
from itertools import permutations
from math import comb, erf, factorial, sqrt

from pa_orbits import fourth_moments, harmonics, pair_terms, ratios


def pairings(items):
    if not items:
        yield ()
        return
    for j in range(1, len(items)):
        edge = items[0], items[j]
        for rest in pairings(items[1:j]+items[j+1:]):
            yield (edge,)+rest


def free_labels(matching):
    labels = [0, 1, 2]
    for i, j in matching:
        x = labels[i//2 % 3]
        y = labels[j//2 % 3]
        labels = [x if t == y else t for t in labels]
    return len(set(labels))


def exact():
    # The difficult off-diagonal case must have no possible common edge.
    total = retained = 0
    triple_edges, free_edges = set(), set()
    for m in pairings(tuple(range(12))):
        total += 1
        b = free_labels(m)
        if b == 3:
            free_edges.update(m)
        if any(i//2 == j//2 for i, j in m):
            continue
        retained += 1
        a = sum(j < 6 for i, j in m)
        assert a == sum(i >= 6 for i, j in m)
        assert a+b <= 4
        if a == 3:
            triple_edges.update(m)
    assert total == 10395 and triple_edges and free_edges
    assert not (triple_edges & free_edges)
    print(total, "Haar pairings checked,", retained, "without block traces")

    count = 0
    for n in range(4, 65):
        seq = ratios(n, "sign", 160)[1::2]
        assert seq[0] == F(2, n+2)
        assert seq[1] == F(12, (n+1)*(n+6))
        assert seq == sorted(seq, reverse=True)
        for group, d, l in [("permutation-even", n-1, 4), ("permutation", n-1, 3),
                            ("signed-permutation", n, 4)]:
            seq = ratios(n, group, 160)
            assert seq[l-1] == F(1, harmonics(d, l))
            for k, r in enumerate(seq, 1):
                assert r <= F(comb(d-2+k//4, d-2), comb(d-2+k, d-2))
                if n >= 12:
                    assert r <= seq[l-1]
                count += 1
        for centered in (True, False):
            mu, var = fourth_moments(n, centered)
            assert 0 < mu < 1 and var > 0
    print(count, "permutation dimension bounds checked")

    # Hermite product and bivariate remainder, using exact Gaussian moments.
    def moment(j):
        return F(factorial(2*j), 2**j*factorial(j))
    for j in range(12):
        # (x^2-1)^2/2 = 1 + 2(x^2-1) + (x^4-6x^2+3)/2
        u, v, w = [moment(j+i) for i in range(3)]
        assert (w-2*v+u)/2 == u+2*(v-u)+(w-6*v+3*u)/2
    for i in range(1, 20):
        rho = F(i, 20)
        # Second moment of a mixture of the two opposite signed correlations.
        m = (1/(1-rho*rho)+1/(1+rho*rho))/2
        assert m-1-rho**4 == rho**8/(1-rho**4)
    print("Hermite identity and 19 bivariate second moments checked")


def numerical():
    import numpy as np
    from scipy.integrate import quad
    from scipy.special import beta
    from hub import scores, signflip_pvalue
    from simulate_pa_orbits import signs

    calls = 0
    for n in (5, 6, 9, 20, 50):
        for method in ("sign", "permutation-even", "signed-permutation"):
            d = n-int(method == "permutation-even")
            for x in (.25, 1., 1.7):
                f, c = pair_terms(n, method, x)
                def density(t):
                    return (1-t*t)**((d-3)/2)/beta(.5, (d-1)/2)
                def kernel(t):
                    if method == "sign":
                        return (d*t*t-1)/sqrt(d-1)
                    return ((d+2)*(d+4)*t**4-6*(d+2)*t*t+3)/((d-1)*(d+1))
                assert abs(2*quad(density, 0, x/sqrt(d))[0]-f) < 1e-10
                assert abs(2*quad(lambda t: kernel(t)*density(t), 0, x/sqrt(d))[0]-c) < 1e-10
                calls += 1
    print(calls, "integrated spherical CDF and leading coefficient pairs checked")

    rng = np.random.default_rng(35832)
    for n in range(5, 9):
        x = rng.normal(size=(2, n))
        x /= np.linalg.norm(x, axis=1, keepdims=True)
        words = ((np.arange(2**n)[:, None] >> np.arange(n)) & 1)*2-1
        z = words @ (x[0]*x[1])
        assert signs(*x, 1/sqrt(n)) == np.mean(abs(z) <= 1/sqrt(n))
        for centered in (False, True):
            y = x.copy()
            if centered:
                y -= y.mean(axis=1, keepdims=True)
                y /= np.linalg.norm(y, axis=1, keepdims=True)
            d = n-int(centered)
            mu, var = map(float, fourth_moments(n, centered))
            # Directly average the zonal polynomial. For signed permutations
            # integrate signs analytically using the fourth Rademacher moment.
            a = y[0][np.array(list(permutations(range(n))))]*y[1]
            if centered:
                t2 = a.sum(axis=1)**2
                t4 = t2**2
            else:
                t2 = (a*a).sum(axis=1)
                t4 = 3*t2**2-2*(a**4).sum(axis=1)
            mean = ((d+2)*(d+4)*t4.mean()-6*(d+2)*t2.mean()+3)/((d-1)*(d+1))
            pred = np.prod((y**4).sum(axis=1)-mu)/(var*harmonics(d, 4))
            assert abs(mean-pred) < 1e-11
    print("4 direct sign counts and 8 fourth-degree permutation projections checked")

    for n, p in ((10, 4), (25, 5), (45, 50)):
        a = rng.normal(size=(n, p))
        seed = 5592
        val = signflip_pvalue(a, rng=np.random.default_rng(seed), draws=31)
        gen = np.random.default_rng(seed)
        matrices = [a*(2*gen.integers(0, 2, size=a.shape, dtype=np.int8)-1) for _ in range(31)]
        assert (1+sum(scores(x)[0] >= scores(a)[0] for x in matrices))/32 == val
        assert signflip_pvalue(a*np.arange(1, p+1), rng=np.random.default_rng(seed),
                               draws=31) == val
    # In a diagonal support every decision ties, regardless of the signs.
    assert signflip_pvalue(np.eye(7), rng=rng, draws=15) == 1
    print("Sign rank, scaling and tie checks passed")

    # Estimate total variation directly by E_Q[(1-L)_+] for a folded pair.
    n, reps = 4096, 8000
    for h in (.5, 1., 1.5):
        rho = sqrt(h/sqrt(n))
        vals = []
        for batch in range(reps//100):
            x, y = rng.normal(size=(2, 100, n))
            t = rho*x*y/(1-rho*rho)
            loglr = (-.5*np.log1p(-rho*rho)-.5*rho*rho*(x*x+y*y)/(1-rho*rho)
                     +np.log(np.cosh(t))).sum(axis=1)
            vals.extend(-np.expm1(np.minimum(0., loglr)))
        limit = erf(h/(2*sqrt(2)))
        print("folded two-column h, measured TV, standard error, limit", h,
              np.mean(vals), np.std(vals, ddof=1)/sqrt(reps), limit)
        assert abs(np.mean(vals)-limit) < .035


if __name__ == "__main__":
    exact()
