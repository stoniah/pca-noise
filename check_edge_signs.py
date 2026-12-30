"""Exact sphere and Dirichlet checks. Call numerical() for matrix calculations."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import comb, prod, sqrt


@lru_cache(None)
def rising(a, k):
    return prod(a+i for i in range(k))


@lru_cache(None)
def moment(d, a, word):
    return F(prod(rising(a, t) for t in Counter(word).values()), rising(d*a, len(word)))


def basis(d, k):
    # The last margin is one minus the sum of the others.
    return [word for j in range(1, k+1)
            for word in combinations_with_replacement(range(d-1), j)]


def covariance(d, a, words):
    return [[moment(d, a, tuple(sorted(x+y)))-moment(d, a, x)*moment(d, a, y)
             for y in words] for x in words]


def margin_check(n, p, a, k):
    # Compute cross moments by conditioning on each entire row of the table.
    # Given the row totals, each column monomial becomes a polynomial in them.
    rows, cols = basis(n, k), basis(p, k)
    rc = covariance(n, p*a, rows)
    cc = covariance(p, n*a, cols)
    cross = [[] for _ in rows]
    for col in cols:
        expansion = Counter()
        for assignment in product(range(n), repeat=len(col)):
            by_row = [[] for _ in range(n)]
            for i, j in zip(assignment, col):
                by_row[i].append(j)
            coefficient = prod(moment(p, a, tuple(w)) for w in by_row)
            expansion[tuple(sorted(assignment))] += coefficient
        assert sum(c*moment(n, p*a, u) for u, c in expansion.items()) == moment(p, n*a, col)
        for word, line in zip(rows, cross):
            both = sum(c*moment(n, p*a, tuple(sorted(word+u))) for u, c in expansion.items())
            line.append(both-moment(n, p*a, word)*moment(p, n*a, col))
    dn, dp = (F(d-1, d*(d*a+1)) for d in (n, p))
    mat = [[dp*t for t in r]+x for r, x in zip(rc, cross)]
    mat.extend(list(x)+[dn*t for t in r] for r, x in zip(cc, zip(*cross)))
    # Exact PSD check. Singularity shows that the bound is attained.
    zeros = 0
    for i, row in enumerate(mat):
        pivot = row[i]
        assert pivot >= 0
        if not pivot:
            assert not any(row[i:])
            zeros += 1
        else:
            for j in range(i+1, len(mat)):
                # Only the upper triangle is updated.
                factor = row[j]/pivot
                for l in range(j, len(mat)):
                    mat[j][l] -= factor*row[l]
    assert zeros >= 1


def exact():
    count = 0
    for n in range(3, 104):
        # For two columns lambda = 1+|t|. Use (lambda-1)^(2k) as the test.
        m = F(1)
        for k in range(21):
            nxt = m*F(2*k+1, n+2*k)
            assert n*nxt-m == 2*k*(m-nxt)
            m = nxt
            count += 1
    print(count, "exact spherical integration-by-parts identities checked")
    count = 0
    for n, p, k in [(2, 2, 7), (2, 3, 5), (3, 3, 4), (3, 4, 3), (4, 4, 3)]:
        for a in [F(1, 2), F(1), F(7, 3)]:
            margin_check(n, p, a, k)
            count += 1
    print(count, "exact Dirichlet margin covariance bounds attained")


def numerical():
    import numpy as np
    from edge_signs import edge, leading_shifts, modifiers

    rng = np.random.default_rng(216544)
    checks = 0
    for n, p in ((4, 3), (8, 8), (9, 14), (41, 18), (28, 90)):
        for _ in range(18):
            x = rng.standard_normal((n, p))
            u = x/np.linalg.norm(x, axis=0)
            a = u @ u.T
            lam, v = np.linalg.eigh(a)
            leading = lam[-1]
            w = v[:, -1]
            r = (u*(a @ u)).sum(axis=0)
            weights = w @ u
            m = leading**2-r @ (weights**2)
            grad = 4*(a @ u-u*r)
            eps = 2.e-6
            der = 0.
            for sign in (-1, 1):
                y = u+sign*eps*grad
                y /= np.linalg.norm(y, axis=0)
                der += sign*np.linalg.eigvalsh(y @ y.T)[-1]/(2*eps)
            np.testing.assert_allclose(der, 8*m, rtol=3e-6, atol=1e-6)

            # Direct pair formula and independent rescalings.
            z, y = modifiers(x)
            pairs = sum(n*np.dot(u[:, i]**2, u[:, j]**2)-1
                        for j in range(p) for i in range(j))
            target = (n+2)*pairs/(2*sqrt((n-1)*comb(p, 2)))
            np.testing.assert_allclose(z, target, atol=1e-11)
            np.testing.assert_allclose(modifiers(u*rng.normal(size=p))[0], z, atol=1e-11)
            cov = x.T @ x/n
            b, h = edge(n, p)
            tau = np.trace(cov)/p
            values = np.linalg.eigvalsh(cov)
            raw = (values[-1]-b)/h
            normalized = (np.linalg.eigvalsh(cov/tau)[-1]-b)/h
            np.testing.assert_allclose(raw, tau*normalized+(tau-1)*b/h, atol=1e-10)
            np.testing.assert_allclose(leading_shifts(x)[1], (tau-1)*b, atol=1e-12)

            # Generalized eigenvalue test z D - W > 0.
            for t in [leading-.002, leading+.002]:
                q = np.linalg.eigvalsh(t*np.diag(np.diag(cov))-cov)
                assert (q[0] > 0) == (t > leading)
            checks += 1
    print(checks, "finite-difference gradients, pair scores, trace identities and brackets checked")

    # Exact sign projection of the second spectral moment for small matrices.
    for n, p in ((4, 3), (5, 3), (4, 4)):
        x = rng.normal(size=(n, p))
        x /= np.linalg.norm(x, axis=0)
        words = np.array(list(product([-1, 1], repeat=(n-1)*(p-1))))
        u = np.broadcast_to(x, (len(words), n, p)).copy()
        u[:, 1:, 1:] *= words.reshape(-1, n-1, p-1)
        gram = u.transpose(0, 2, 1) @ u
        square = (gram**2).sum(axis=(1, 2))
        sd = 2*sqrt(comb(p, 2))*sqrt(2*(n-1)/(n+2))/n
        attained = ((square.mean()-p-p*(p-1)/n)/sd)
        np.testing.assert_allclose(attained, sqrt(2/(n+2))*modifiers(x)[0], atol=1e-12)
    print("Three full relative-sign orbits checked")


if __name__ == "__main__":
    exact()
