"""Exact and independent numerical audits for polar-audit.md and polar-power.md."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, prod

from check_overlap import det


def minors(x):
    out = []
    for k in range(1, 5):
        sets = list(combinations(range(4), k))
        out.append([det([[x[i][j] for j in cols] for i in rows])
                    for rows, cols in product(sets, repeat=2)])
    return out


def series(poly, order):
    """Coefficients of D(u)^(-1/2) using 2D f' + D' f = 0."""
    out = [F(1)]
    for k in range(1, order+1):
        out.append(-sum((2*k-j)*poly[j-1]*out[k-j]
                        for j in range(1, min(k, 4)+1))/(2*k))
    return out


def power_counts(x, order):
    # Monomial exponents of (t' X t)^k, prior to Gaussian normalization.
    terms = []
    for i, j in product(range(4), repeat=2):
        if x[i][j]:
            terms.append((i, j, x[i][j]))
    p = {(0, 0, 0, 0): 1}
    yield p
    for _ in range(order):
        nxt = Counter()
        for powers, amount in p.items():
            for i, j, value in terms:
                idx = list(powers)
                idx[i] += 1
                idx[j] += 1
                nxt[tuple(idx)] += amount*value
        yield nxt
        p = nxt


def cycle(order=6):
    # X has alternating diagonal +/-1 and iid edges in {0,2,-2} with
    # probabilities (10,3,3)/16. The actual covariance is I+tX for small t.
    snapshots = []
    for diag, *edges in product((-1, 1), *[(0, 2, -2)]*4):
        x = [[0]*4 for _ in range(4)]
        for i, a in enumerate(edges):
            x[i][i] = diag*(-1)**i
            x[i][(i+1) % 4] = x[(i+1) % 4][i] = a
        probability = prod(3 if a else 10 for a in edges)
        # X^2 is I plus four times two 2x2 Gram blocks. Keep ||X|| <= 3.
        u, v, w, z = (a//2 for a in edges)
        first = 2-u*u-z*z
        second = 2-v*v-w*w
        keep = min(first, second) >= 0 and first*second >= (u*v+z*w)**2
        snapshots.append((minors(x), list(power_counts(x, order)), probability, keep))
    for restrict in (False, True):
        sample = [s for s in snapshots if s[-1] or not restrict]
        mass = sum(s[2] for s in sample)
        counts = Counter()
        for (x, _, a, _), (y, _, b, _) in product(sample, repeat=2):
            # Cauchy-Binet computes det(I-uXY) via compound matrices.
            poly = tuple((-1)**j*sum(t*r for t, r in zip(xj, yj))
                         for j, (xj, yj) in enumerate(zip(x, y), 1))
            counts[poly] += a*b
        sec = [F(0)]*(order+1)
        for poly, weight in counts.items():
            for k, val in enumerate(series(poly, order)):
                sec[k] += val*F(weight, mass**2)
        for k in range(order+1):
            avg = Counter()
            for _, moments, weight, _ in sample:
                for idx, value in moments[k].items():
                    avg[idx] += weight*value
            numerator = sum(val**2*prod(factorial(i) for i in idx)
                            for idx, val in avg.items())
            chaos = F(numerator, (2**k*factorial(k)*mass)**2)
            assert chaos == sec[k]
            if k % 2:
                assert not chaos
        if not restrict:
            assert mass == 2*16**4 and sec[2::2] == [6, F(331, 2), F(108083, 8)]
        else:
            assert len(sample) == 82 and F(mass, 2*16**4) == F(7031, 8192)
            assert sec[2] == F(207383811, 49434961)
        print("cycle draws, retention, chi-square coefficients 4/8/12", len(sample),
              F(mass, 2*16**4), *(str(sec[k]) for k in (2, 4, 6)))


def polar():
    # Eigenvalues on constants, the positive nonconstant space, and the
    # negative space. Cross-check with entrywise calculations.
    for q in range(3, 202, 2):
        n = q**4
        d = (q-1)*(q*q+1)
        h = q*q-q+1
        g = F(d+(n-1)*(q-1), q*q)
        assert g == d
        sizes = (1, n-1-d, d)
        theta = F(n, n+2*d)
        f = F(2, d*d)
        spectrum = (f*d, f*(q-1), f*(theta-1)*h)
        diag = sum(x*k for x, k in zip(spectrum, sizes))/n
        assert diag == f*theta*h*d/n
        assert spectrum[-1]+2*diag == 0
        edge = f*(1-theta*F(h*h, n))
        coeff = f*theta*h/(q*q)
        assert edge == f-coeff+coeff*F(d-q+1, n) > 0
        nonedge = coeff*F(d-q+1, n)
        norm = sum(x*x*k for x, k in zip(spectrum, sizes))
        assert norm == n*(diag**2+d*edge**2+(n-1-d)*nonedge**2)
        assert (norm+2*n*diag**2)/8 == F(n, 4*d)*edge
        original = (d*d+(n-d-1)*(q-1)**2+2*n*F(h*d, n)**2)*F(1, 2*d**4)
        assert original > F(n, 4*d)*edge
    print("100 rational parameter, weight, norm and complementary slackness checks")


def numerical():
    import numpy as np
    from check_pair import connections
    from pair_sphericity import score as dense_score
    from polar_power import coefficients, limiting_power, pvalue, score

    rng = np.random.default_rng(763547)
    for q in (3, 5):
        n = q**4
        sites = np.array(list(product(range(q), repeat=4)))
        codes = np.array([q**3, q*q, q, 1])
        a = np.zeros((n, n))
        for delta in connections(q):
            a[np.arange(n), ((sites+delta) % q) @ codes] = 1
        d = int(a[0].sum())
        theta = n/(n+2*d)
        eig, v = np.linalg.eigh(a)
        neg = (v*np.maximum(0., -eig)) @ v.T
        c = 2*(a+theta*neg)/d**2
        u, w, j = coefficients(q, ridge=False)
        assert coefficients(np.int8(q), ridge=False) == (u, w, j)
        np.testing.assert_allclose(c, u*np.eye(n)+w*a+j, atol=1e-14)
        k = c+2*np.diag(c.diagonal())
        assert np.linalg.eigvalsh(k).min() >= -1e-12
        np.testing.assert_allclose(k @ neg, 0., atol=1e-11)
        c += np.eye(n)/q**6
        for blocks in (1, 2, 3):
            x = rng.normal(size=(blocks, n))
            matrix = np.kron(np.eye(blocks), c)
            val = dense_score(x.ravel(), matrix)/8
            np.testing.assert_allclose(score(x, q, chunk=1), val, atol=1e-12)
            np.testing.assert_allclose(score(-3*x, q), val, atol=1e-12)
        if q == 3:
            # Realize the actual raw profiles with partial and full activation.
            i, j = np.nonzero(np.triu(a))
            rows = np.arange(len(i))
            frame = np.zeros((n+2*len(i), n))
            frame[:n] = np.eye(n)/np.sqrt(2)
            for offset, sign in ((0, 1), (len(i), -1)):
                frame[n+offset+rows, i] = 1/(2*np.sqrt(d))
                frame[n+offset+rows, j] = sign/(2*np.sqrt(d))
            np.testing.assert_allclose(frame.T @ frame, np.eye(n), atol=1e-14)
            for prob in (.4, 1.):
                width, ceiling = .5, 3.
                t = prob*width**2
                delta = width/np.sqrt(q)
                lam = ceiling-t/width-2*delta
                active = rng.random(len(i)) < prob
                plus = rng.random(len(i)) < .5
                off = np.zeros_like(a)
                off[i, j] = active*np.where(plus, width/d, -width/d)
                off += off.T.copy()
                loss = abs(off).sum(axis=1)
                h = q*q-q+1
                diag = np.sqrt(2*t*theta/h)/d * (neg @ rng.choice([-1, 1], n))
                single = ceiling+2*(loss-t/width+diag-2*delta)
                raw = np.r_[single, np.where(active & ~plus, 1., ceiling),
                            np.where(active & plus, 1., ceiling)]
                assert 1. <= raw.min() <= raw.max() <= ceiling
                cov = frame.T @ (raw[:, None]*frame)
                np.testing.assert_allclose(cov, np.diag(lam+diag)+off, atol=1e-14)
                np.testing.assert_allclose(cov.trace()/n, lam)
                np.testing.assert_allclose(d*(off**2).sum()/n, width**2*active.mean())
                assert np.all(ceiling-cov.diagonal() >= loss-1e-14)
    print("Compressed raw profiles, edge fractions and scale ceiling passed")
    x = rng.normal(size=(3, 81))
    ref = np.random.default_rng(181).normal(size=(41, *x.shape))
    expected = (1+sum(score(y, 3) >= score(x, 3) for y in ref))/42
    assert pvalue(x, 3, np.random.default_rng(181), draws=41) == expected
    assert abs(limiting_power(.05, 1, 3, 1, 0)-.05) < 1e-14
    assert .05 < limiting_power(.05, 1, 3, 1, .25) < 1
    assert limiting_power(.05, 1, 3, 1, .25001) == 1
    print("Dense vs Fourier scores, rank, weight projectors and boundary cases passed")

    # Independent quadrature for the mean and null variance of a general
    # indefinite quartic score and its decomposition under a changed covariance.
    nodes, weights = np.polynomial.hermite_e.hermegauss(5)
    idx = np.array(list(product(range(5), repeat=4)))
    z = nodes[idx]
    measure = weights[idx].prod(axis=1)/(2*np.pi)**2
    for _ in range(24):
        c = rng.normal(size=(4, 4))
        c = (c+c.T)/2
        diag = c.diagonal()
        a = rng.normal(size=(4, 4))
        cov = np.eye(4)+a @ a.T/4
        e = cov-np.eye(4)
        v = e.diagonal()
        k = c+2*np.diag(diag)

        def h(x):
            y = x*x-1
            return ((y @ c*y).sum(axis=1)-4*y @ diag-2*diag.sum())/8

        np.testing.assert_allclose(h(z)**2 @ measure,
                                   ((c*c).sum()+2*diag @ diag)/8)
        l = np.linalg.cholesky(cov)
        val = h(z @ l.T)
        mu = (v @ k @ v + 2*((c*e*e).sum()-diag @ (v*v)))/8
        np.testing.assert_allclose(val @ measure, mu, atol=1e-11)
        # The second chaos has coefficient 6/8 times the contracted tensor.
        contract = (np.diag(c @ v)+2*c*e)/3
        target = 1.5*l.T @ contract @ l
        got = (z.T*(measure*val)) @ z-mu*np.eye(4)
        np.testing.assert_allclose(got, target, atol=1e-11)
    print("24 quartic means, null variances and second-order projections passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled")
    cycle()
    polar()
