"""Exact angular moments and independent derivative checks for edge-triangle.md."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import comb, prod


@lru_cache(None)
def cosine(n, k):
    if k % 2:
        return Q(0)
    return Q(prod(range(1, k, 2)), prod(range(n, n+k, 2)))


def budgets():
    # Positive exponents here denote decay in n, except for eps and padding.
    eps = Q(1, 1000)
    padding = Q(1, 100)
    start, stop = Q(12, 25), Q(1, 8)
    assert 4*start < 2 and 2*start < 1 and Q(7, 2)*start < 2
    assert Q(49, 100)+eps < Q(1, 2)
    assert Q(49, 100)-(1-Q(3, 2)*start) > padding
    assert Q(1, 2)-2*eps-start > padding
    assert 2*padding-8*eps > 0
    compressed = min(Q(3, 4)*start-padding,
                     Q(1, 2)-eps-padding-start/4,
                     Q(1, 2)-5*eps-stop, Q(1, 2)-5*eps)
    assert compressed == Q(35, 100)
    assert min(Q(7, 8), Q(1, 3)+compressed)+2 > Q(8, 3)
    small = Q(1, 2)+padding
    assert min(small+Q(5, 6), small+Q(5, 4)-Q(1, 3)) > Q(4, 3)
    assert 2*Q(5, 6)-Q(1, 3) == Q(4, 3)


def exact():
    budgets()
    for n in (3, 4, 5, 6, 8, 13, 30, 101, 100000):
        @lru_cache(None)
        def tilted(k, j):
            return sum((-1)**i * comb(j, i)*cosine(n, k+2*i)
                       for i in range(j+1))

        @lru_cache(None)
        def moment(a, b, c):
            # For three unit columns the last cosine is xy+sqrt((1-x^2)(1-y^2))z.
            return sum(comb(c, 2*j)*cosine(n-1, 2*j)
                       * tilted(a+c-2*j, j)*tilted(b+c-2*j, j)
                       for j in range(c//2+1))

        def pair(f, g):
            return sum(x*y*moment(a+i, b+j, c+k)
                       for x, a, b, c in f for y, i, j, k in g)

        one = [(Q(1), 0, 0, 0)]
        q = [(1, 0, 0, 2), (-Q(1, n), 0, 0, 0)]
        tri = [(1, 1, 1, 1), (-Q(1, n), 2, 0, 0), (-Q(1, n), 0, 2, 0),
               (-Q(1, n), 0, 0, 2), (Q(2, n*n), 0, 0, 0)]
        mix = [(1, 2, 2, 0), (-Q(1, n), 2, 0, 0),
               (-Q(1, n), 0, 2, 0), (Q(1, n*n), 0, 0, 0)]
        quart = [(1, 0, 0, 4), (-Q(6, n+4), 0, 0, 2),
                 (Q(3, (n+2)*(n+4)), 0, 0, 0)]
        assert pair(q, one) == pair(tri, q) == pair(tri, one) == 0
        assert pair(quart, one) == pair(quart, q) == 0
        assert pair(quart, quart) == Q(24*(n-1)*(n+1),
                                        n*(n+2)**2*(n+4)**2*(n+6))
        assert pair(mix, mix) == pair(q, q)**2
        assert pair(mix, q)/pair(q, q) == Q(2, n*(n+2))
        assert pair(mix, tri)/pair(tri, tri) == Q(4, n+4)
        scale = Q(2, n*(n+2))
        var = pair(tri, tri)
        assert var == scale**3*Q((n-1)*(n+2)*(n-2)*(n+4), 8*n)
        signed = n*(cosine(n, 4)-Q(1, n*n))**3 + (
            n*(n-1)*(Q(1, n*(n+2))-Q(1, n*n))**3)
        assert signed/var == Q(8, (n+2)*(n+4))
        assert n**5*signed/8 == Q(n*(n-1)*(n-2), (n+2)**3)
    print("Triangle: exact cosine, mixed regression and projection checks in 9 dimensions")


def haar_means():
    """Compare direct rotated kernels with exact integration over two rows."""
    import numpy as np
    from check_edge_signs import moment
    gen = np.random.default_rng(117473)
    worst = 0
    for n, p in ((7, 5), (6, 6), (5, 7)):
        lam = [Q(k, 3) if k <= n else Q(0) for k in range(1, p+1)]
        # E [V_ia^2 (lambda_a - m1) ((m2 - m1^2)/(p+1) - 1/(n+4))]
        # under the Dirichlet law of squared coordinates in the first row.
        vals = []
        for a in range(p):
            def avg(*powers):
                return sum(moment(p, Q(1, 2), tuple(sorted((a,)+indices))) *
                           prod(lam[i]**j for i, j in zip(indices, powers))
                           for indices in product(range(p), repeat=len(powers)))
            v = ((lam[a]*(avg(2)-avg(1, 1))-avg(1, 2)+avg(1, 1, 1))/(p+1)
                 - (lam[a]*avg()-avg(1))/(n+4))
            vals.append(3*p*n*float(v))
        samples = []
        for _ in range(32):
            V, _ = np.linalg.qr(gen.standard_normal((1024, p, p)))
            gram = (V*np.array(lam, dtype=float)) @ V.swapaxes(1, 2)
            K = n*gram*(gram**2-3/(n+4))*(1-np.eye(p))
            samples.append((V*(K @ V)).sum(1))
        obs = np.concatenate(samples)
        err = (obs.mean(0)-vals)*np.sqrt(len(obs))/obs.std(0, ddof=1)
        worst = max(worst, abs(err).max())
    print(f"Haar cubic kernel means: largest absolute discrepancy {worst:.3f} SE")
    assert worst < 6


def numerical():
    import numpy as np
    from edge_signs import correlation_terms, edge, modifiers
    from simulate_edge_triangle import probes
    haar_means()
    rng = np.random.default_rng(81575)

    def scores(u):
        n, p = u.shape
        C = u.T @ u
        T = sum(6*(C[i, j]*C[i, k]*C[j, k]
                   -(C[i, j]**2+C[i, k]**2+C[j, k]**2)/n+2/n**2)
                for i, j, k in combinations(range(p), 3))
        t = C[np.triu_indices(p, 1)]
        quart = n*np.sum(t**4-6*t**2/(n+4)+3/((n+2)*(n+4)))
        mixed = np.sqrt(n)*np.sum((np.sum(C**2, axis=1)-1-(p-1)/n)**2)
        return np.array([T, quart, mixed])

    checked = 0
    for n, p in ((3, 3), (4, 5), (7, 7), (14, 6), (9, 15), (30, 18)):
        for _ in range(12):
            x = rng.standard_normal((n, p))
            u = x/np.linalg.norm(x, axis=0)
            C = u.T @ u
            vals, vecs = np.linalg.eigh(C)
            top = vals[-1]
            z = vecs[:, -1]*np.sqrt(top)
            v = u @ z/top
            direction = 2*(np.outer(v, z)-u*z**2)

            def at(e):
                a = u+e*direction
                return scores(a/np.linalg.norm(a, axis=0))

            eps = 2e-6
            fd = (at(eps)-at(-eps))/(2*eps)
            b, h = edge(n, p)
            g, _, t, kernel, _ = probes(u)
            np.testing.assert_allclose(t*6*b*(p/n)/(n*h), scores(u)[0],
                                       atol=1e-10)
            off = C-np.eye(p)
            H = n*off*(off**2-3/(n+4))
            r = (C*C).sum(-1)
            a = np.sqrt(n)*(r-1-(p-1)/n)
            analytic = [g*36*b*p/n, 8*(kernel-(H*off).sum(-1) @ (z*z)),
                        8*a @ ((2*top-1-r)*z**2-(off*off) @ (z*z))]
            np.testing.assert_allclose(fd, analytic, atol=8e-7, rtol=2e-7)
            first, second = correlation_terms(x)
            pairs = comb(p, 2)
            np.testing.assert_allclose(first, 2*b*np.sqrt(p/n)*modifiers(x)[0]
                                       / (h*np.sqrt((n-1)*pairs)), atol=1e-12)
            diag = u*u-1/n
            direct = sum(6*np.sum(diag[:, i]*diag[:, j]*diag[:, k])
                         for i, j, k in combinations(range(p), 3))
            if n == p == 3:
                avg = np.mean([scores(u*np.array(bits).reshape(n, p))[0]
                               for bits in product((-1, 1), repeat=n*p)])
                np.testing.assert_allclose(direct, avg, atol=5e-14)
            signed = 36*comb(p, 3)*(2/(n*(n+2)))**3*(n-1)*(n-2)/n
            np.testing.assert_allclose(second, direct*6*b*p/(n*n*h)
                                       * 8/((n+2)*(n+4)*signed), atol=1e-12)
            scaled = np.stack((x*1e175, x*1e-199))
            np.testing.assert_allclose(correlation_terms(scaled),
                                       [[first]*2, [second]*2], atol=1e-12)
            checked += 1
    print(f"Triangle: {checked} gradient triples plus signed shifts and exhaustive orbits")


if __name__ == "__main__":
    exact()
