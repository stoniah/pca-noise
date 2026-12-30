"""Exact checks for leverage-test.md and sparse-audit.md. NumPy optional."""
from fractions import Fraction as F
from itertools import product


def mm(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def flip(a):
    return list(zip(*a))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def inverse(a):
    n = len(a)
    rows = [list(row)+[F(i == j) for j in range(n)] for i, row in enumerate(a)]
    for i, row in enumerate(rows):
        # Both coefficient matrices are strictly diagonally dominant.
        pivot = row[i]
        assert pivot
        rows[i] = [x/pivot for x in row]
        for j in range(n):
            if j != i:
                rows[j] = [x-rows[j][i]*y for x, y in zip(rows[j], rows[i])]
    return [row[n:] for row in rows]


def rational_projectors():
    for n in range(3, 8):
        for vec in ([1]*n, list(range(1, n+1)), [0]*(n-2)+[1, 2]):
            base = [[F(int(i == j))-F(2*x*y, dot(vec, vec))
                     for j, y in enumerate(vec)] for i, x in enumerate(vec)]
            for r in sorted({1, n//2, n-1, n}):
                u = [row[:r] for row in base]
                yield mm(u, flip(u)), r


def exact():
    cases = frames = mixed = 0
    for p, r in rational_projectors():
        frames += 1
        n = len(p)
        assert mm(p, p) == p
        idx = range(n)
        h = [p[i][i] for i in idx]
        assert sum(h) == r
        good = [i for i in idx if h[i] > F(2, 3)]
        bad = [i for i in idx if 0 < h[i] <= F(2, 3)]
        mixed += bool(good and bad)
        # Work with the symmetric unnormalized Gram matrix, independently
        # of the row-stochastic implementation.
        a = [[x*x for x in row] for row in p]
        g = [[a[i][j] for j in good] for i in good]
        minus = [[a[i][j]*(1 if i == j else -1) for j in good] for i in good]
        pos, neg = inverse(g), inverse(minus)
        assert all(abs(x) <= y for row, other in zip(pos, neg)
                   for x, y in zip(row, other))
        rhs = [sum(a[i][j] for j in bad) for i in good]
        f = [F(i in bad) for i in idx]
        for i, row in zip(good, neg):
            f[i] = dot(row, rhs)
        assert all(0 <= z <= 1 for z in f)
        assert dot(h, f) <= 4*sum(h[j] for j in bad)
        for raw in product((0, 1), repeat=n):
            d = [z-dot(h, raw)/r for z in raw]
            c = [[sum(p[i][k]*p[k][j]*d[k] for k in idx) for j in idx] for i in idx]
            y = [c[i][i] for i in idx]
            mass = sum(dot(row, row) for row in c)
            assert mass == dot(d, y) and sum(y) == 0
            baseline = sum(y[i]**2/h[i] for i in good+bad)
            assert mass <= 3*baseline + dot(f, list(map(abs, y)))
            assert mass <= baseline + sum((1-h[i])*abs(y[i]) for i in idx)
            # Direct Frobenius tail check after deleting at most twice the
            # codimension. This includes projections with actual zero rows.
            k = 2*(n-r)
            diag = sorted((abs(x-z) for x, z in zip(d, y)), reverse=True)
            off = mass-dot(y, y)
            assert dot(diag[k:], diag[k:]) <= off
            assert sum(diag[k:])**2 <= 2*k*off
            cases += 1
    print("Exact leverage and diagonal tail checks, projections/mixed/profiles:",
          frames, mixed, cases)


def numerical():
    import numpy as np
    from leverage_test import weights, score, pvalue
    rng = np.random.default_rng(601)
    examples = 0

    # Integrate the bivariate quartic identity across each pair of frame
    # directions by tensor quadrature in the independent Gaussian coordinates.
    nodes, w = np.polynomial.hermite_e.hermegauss(5)
    keys = np.array(list(product(range(5), repeat=4)))
    z = nodes[keys]
    measure = w[keys].prod(axis=1)/(2*np.pi)**2
    for n in (4, 5, 6, 8, 11):
        for _ in range(6):
            u = np.linalg.qr(rng.normal(size=(n, 4)))[0]
            cov = u.T @ (rng.uniform(.5, 2, n)[:, None]*u)
            lam = cov.trace()/4
            x = z @ np.linalg.cholesky(cov).T
            h = np.sum(u*u, axis=1)
            unit = u/np.sqrt(h[:, None])
            c = unit @ cov @ unit.T
            k = c.diagonal()-lam
            zz = (x @ unit.T)**2
            poly = zz**2-6*lam*zz+3*lam**2
            centered = poly-3*k**2
            np.testing.assert_allclose(measure @ poly, 3*k**2, atol=1e-12)
            np.testing.assert_allclose((centered.T*measure) @ centered,
                                       24*c**4+72*np.outer(k, k)*c**2, atol=2e-11)
            for direct in (True, False):
                g = weights(u, direct=direct)
                hg = h*g
                assert h @ (g*g) <= 4+1e-12
                m = np.sum((cov-lam*np.eye(4))**2)
                signal = hg @ k**2
                penalty = (h @ np.maximum(1-h, 0.)**(4/3) if direct else
                           4*h[h <= 2/3].sum())
                assert m <= 6*signal+1.5*penalty**.75*np.sqrt(signal)+1e-11
                y = x[:9]+rng.normal(size=(9, 4))
                val = score(y, u, direct=direct)
                delta = (y*y).mean(axis=1)-lam
                z2 = (y @ unit.T)**2
                raw = (z2**2-6*lam*z2+3*lam**2) @ hg/3
                raw += -2*delta*((z2-lam) @ hg)+delta**2*hg.sum()
                np.testing.assert_allclose(raw/(lam+delta)**2, val, atol=1e-11)
                examples += 1
    print("Weighted quartic mean, covariance, substitution and mass checks:", examples)

    # Equal leverage, duplicates, zero padding, near-zero leverage, rotation,
    # independent Monte Carlo ranks and extreme but finite scale changes.
    x = rng.normal(size=(41, 12))
    for copies in (1, 2, 5):
        u = np.tile(np.eye(12), (copies, 1))/np.sqrt(copies)
        e = x @ u.T
        cv = len(u)*np.sum(e**4, axis=1)/np.sum(e**2, axis=1)**2-1
        g = weights(u)
        np.testing.assert_allclose(score(x, u), 4*g[0]*(cv-2), atol=1e-12)
        np.testing.assert_allclose(score(x, np.vstack([u, np.zeros(12)])),
                                   score(x, u), atol=1e-12)
    u = np.linalg.qr(rng.normal(size=(16, 12)))[0]
    u = np.linalg.qr(np.vstack([u, 1e-70*rng.normal(size=12)]))[0]
    rot = np.linalg.qr(rng.normal(size=(12, 12)))[0]
    for direct in (True, False):
        val = score(x, u, direct=direct)
        for a in (1e-200, -1e200):
            np.testing.assert_allclose(val, score(a*x @ rot, u @ rot, direct=direct),
                                       atol=1e-11)
        ref = np.random.default_rng(462).normal(size=(41, 12))
        target = (1+sum(score(ref, u, direct=direct) >= val[0]))/42
        assert pvalue(x[0], u, rng=np.random.default_rng(462), direct=direct,
                      draws=41, chunk=7) == target
        assert score(np.zeros(12), u, direct=direct) == 0
    print("Equal-leverage reduction, singular cases, rotation and ranks passed")

    # Verify the local example from the four raw variances and compute
    # the exact known-scale variance in one block by contractions.
    for angle in (.2, .06, .01, 0.):
        co, si = np.cos(angle), np.sin(angle)
        frame = np.array([[co, si], [co, -si], [si, co], [si, -co]])/np.sqrt(2)
        eta = .45
        raw = np.array([1+eta, 1-eta]*2)
        cov = frame.T @ (raw[:, None]*frame)
        s = np.sin(2*angle)
        np.testing.assert_allclose(cov, [[1, eta*s], [eta*s, 1]], atol=1e-14)
        c = 2*frame @ cov @ frame.T
        k = c.diagonal()-1
        np.testing.assert_allclose(k, eta*s*s*np.array([1, -1]*2), atol=1e-14)
        block_variance = (24*c**4+72*np.outer(k, k)*c**2).sum()/36
        if angle == 0.:
            np.testing.assert_allclose(block_variance, 16/3)
        u = np.zeros((14, 12))
        u[:10, :10] = np.eye(10)
        u[10:, 10:] = frame
        np.testing.assert_allclose(weights(u), 1/np.sqrt(12)+np.r_[np.zeros(10), np.ones(4)]/np.sqrt(2))
    print("Two-dimensional block shifts, limiting variance and weights passed")

    # Realize Z = BB' by finite sign draws. For a known V compare the
    # observed U after a small rotation of rows. Include sparse, tall, square
    # and nearly square cases, and Z with a null compression.
    def quantities(u, b):
        p = u @ u.T
        sample = np.einsum("ij,il,ik->ljk", u, b, u)
        w = (sample**2).sum(axis=0)
        y = (p*p) @ b
        return w, (y*y).sum(), np.linalg.norm(b-y, axis=1)

    count = exceptions = 0
    signs = np.array(list(product((-1, 1), repeat=4)))
    for r in (8, 19, 40):
        for extra in (0, 1, 2, 6, r):
            n = r+extra
            for kind in range(4):
                if kind < 2:
                    v = np.eye(n, r)
                    if kind == 1:
                        for i in range(r, n):
                            j = i-r
                            v[j, j] = v[i, j] = 2**-.5
                else:
                    v = np.linalg.qr(rng.normal(size=(n, r)))[0]
                b = rng.normal(size=(n, 4))
                b /= np.linalg.norm(b, axis=1, keepdims=True)
                if kind == 0 and extra:
                    b[:r] *= .001
                if kind == 1 and extra:
                    b[r:] = -b[:extra]
                w, y, sigma = quantities(v, b)
                m = w.sum()
                k = 2*extra
                if extra == 0:
                    assert max(sigma) <= 1e-12
                else:
                    t = np.sqrt(m/extra)
                    omit = sigma >= t
                    exceptions += sum(omit)
                    assert sum(omit) <= 128*extra/3
                    assert sigma[~omit].sum() <= 128*np.sqrt(extra*m)/3+1e-12
                    vals = signs @ b.T
                    pp = v @ v.T
                    diag = vals-vals @ (pp**2)
                    np.testing.assert_allclose((diag**2).mean(axis=0), sigma**2, atol=1e-12)
                    for limit in (.01, .5, 3.):
                        capped = np.minimum(abs(diag), limit).sum(axis=1).mean()
                        assert 3/32*np.minimum(sigma, limit).sum() <= capped+1e-12
                        assert capped <= k*limit + np.sqrt(2*k*m)+1e-12
                # Check both interpolation inequalities on a random mask.
                eig, vec = np.linalg.eigh(w)
                pos = (vec*np.maximum(eig, 0.)) @ vec.T
                j = np.linalg.norm(pos)
                s = max(np.count_nonzero(v, axis=1))
                keep = rng.random(w.shape) < .4
                mass = w[keep].sum()
                assert mass <= (8*j*j)**.2*(s*j*j)**.1*np.sqrt(w[keep]).sum()**.7+1e-10
                assert mass <= (8*j*j)**(4/13)*(s*j*j)**(2/13)*keep.sum()**(7/13)+1e-10
                u = v.copy()
                a, c = rng.choice(n, 2, replace=False)
                angle = .042
                co, si = np.cos(angle), np.sin(angle)
                u[[a, c]] = np.array([[co, si], [-si, co]]) @ u[[a, c]]
                eps = np.sum((u-v)**2)
                wu, yu, _ = quantities(u, b)
                assert y <= 2*yu+32*eps+1e-10
                assert m <= 2*wu.sum()+8*eps+1e-10
                assert wu[wu > 4*w].sum() <= 16*eps+1e-10
                count += 1
    print("Shared diagonal tails, masked bounds and nearby bases:", count, exceptions)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled")
    exact()
