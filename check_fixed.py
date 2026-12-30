"""Independent finite checks for fixed-signs.md and fixed-edge.md."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
from math import factorial, prod


def partitions(k):
    """Equality patterns on k ordered positions."""
    if k == 1:
        yield (0,)
        return
    for seq in partitions(k-1):
        for i in range(max(seq)+2):
            yield seq+(i,)


@lru_cache(None)
def orbits(parts):
    """Trace polynomial in unlabeled monomials, including automorphisms."""
    k = sum(parts)
    nxt = []
    for m in parts:
        i = len(nxt)
        nxt.extend(list(range(i+1, i+m))+[i])
    out = Counter()
    for r, c in product(partitions(k), repeat=2):
        a, b = 1+max(r), 1+max(c)
        matrix = [[0]*b for _ in range(a)]
        for t in range(k):
            matrix[r[t]][c[t]] += 1
            matrix[r[t]][c[nxt[t]]] += 1
        shapes = [tuple(matrix[i][j] for i in rows for j in cols)
                  for rows in permutations(range(a))
                  for cols in permutations(range(b))]
        key = min(shapes)
        out[a, b, key, shapes.count(key)] += 1
    return out


def falling(n, a):
    return prod(range(n-a+1, n+1))


def inner(n, p, left, right, signs):
    """Fischer pairing by labeled monomial count times squared coefficients."""
    total = 0
    for v, s in left.items():
        a, b, shape, aut = v
        if signs and any(m % 2 for m in shape):
            continue
        total += (s*right.get(v, 0)*aut*falling(n, a)*falling(p, b)
                  * prod(factorial(m) for m in shape))
    return total


def combine(*terms):
    out = Counter()
    for c, parts in terms:
        for v, s in orbits(parts).items():
            out[v] += c*s
    return out


def leading(parts, signs):
    weights = Counter()
    for (a, b, shape, aut), count in orbits(parts).items():
        if signs and any(m % 2 for m in shape):
            continue
        weights[a, b] += count**2*aut*prod(factorial(m) for m in shape)
    d = max(sum(v) for v in weights)
    return {v: w for v, w in weights.items() if sum(v) == d}


def exact():
    for k in (2, 3, 4):
        assert leading((k,), False) == {(k, k): 2*k}
        assert sum(next(iter(leading((k,), True)))) == k+1
    assert leading((2,), True) == {(1, 2): 8, (2, 1): 8}
    assert leading((3,), True) == {(1, 3): 48, (2, 2): 72, (3, 1): 48}
    assert leading((2, 2), False) == {(4, 4): 32}
    assert leading((2, 2), True) == {(2, 4): 128, (3, 3): 256, (4, 2): 128}
    for n, p in product((3, 5, 23, 100000), repeat=2):
        N = n*p
        mu = Q(n+p+1, N+2)
        a = Q(3*(n+p+2), N+8)
        b = (4*a*(n+p+1)-6)/(6*(N+4))
        h2 = combine((1, (2,)), (-mu, (1, 1)))
        h3 = combine((1, (3,)), (-a, (2, 1)), (b, (1, 1, 1)))
        for h, tails in [(h2, [(1, 1)]), (h3, [(2, 1), (1, 1, 1)])]:
            for t in tails:
                assert inner(n, p, h, orbits(t), False) == 0
        r2, r3 = [Q(inner(n, p, h, h, True), inner(n, p, h, h, False))
                  for h in (h2, h3)]
        assert r2 == Q(2*(n+p+1), (n+2)*(p+2))
        assert 0 < r3 < r2
        if n == p == 100000:
            assert abs(n*n*r3-28) < Q(1, 100)
    print("Fixed signs: star, path and two-cycle counts, 16 Fischer comparisons")


def numerical():
    import numpy as np
    from edge_signs import fixed_shift

    rng = np.random.default_rng(4137)
    for n, p in [(6, 9), (8, 8), (9, 6)]:
        N = n*p
        a = 3*(n+p+2)/(N+8)
        b = (4*a*(n+p+1)-6)/(6*(N+4))
        edge = (1+(p/n)**0.5)**2
        h = edge**(2/3)*(p/n)**(-1/6)*n**(-2/3)
        means = []
        for _ in range(100):
            x = rng.normal(size=(500, n, p))
            x /= np.linalg.norm(x, axis=(1, 2), keepdims=True)
            eig = np.linalg.eigvalsh(p*(x.transpose(0, 2, 1)@x))
            l2, l3 = [(eig**k).sum(-1) for k in (2, 3)]
            top = eig[:, -1]
            psi = np.tanh((top-edge)/h)
            lhs = (l3-p*a*l2+b*p**3)*psi
            rhs = (4*p*top*(1-psi**2)/(6*(N+4)*h)
                   * (3*(top**2-l3/p)-2*p*a*(top-l2/p)))
            means.append([lhs.mean(), rhs.mean()])
        diff = np.subtract(*np.transpose(means))
        z = diff.mean()/(diff.std(ddof=1)/len(diff)**0.5)
        print(n, p, "cubic IBP means", np.mean(means, axis=0), "SE units", round(z, 3))
        assert abs(z) < 6
        np.testing.assert_allclose(fixed_shift(x), fixed_shift(-3*x), atol=1e-12)

    # Reconstruct the shift from exhaustive sign averaging.
    for n, p in [(2, 4), (3, 3), (4, 2)]:
        x = rng.normal(size=(n, p))
        x /= np.linalg.norm(x)
        flips = np.array(list(product((-1, 1), repeat=n*p))).reshape(-1, n, p)
        y = x*flips
        hmean = ((y.transpose(0, 2, 1)@y)**2).sum((1, 2)).mean()
        tau2 = 4*(n-1)*(p-1)*(n+2)*(p+2)/((n*p+2)**2*(n*p+4)*(n*p+6))
        m = 2*(p/n)**0.5*(1+(p/n)**0.5)**2
        expected = 2*m*(hmean-(n+p+1)/(n*p+2))/(p*(n*p+2)*tau2)
        np.testing.assert_allclose(fixed_shift(x), expected, atol=1e-12)


if __name__ == "__main__":
    exact()
