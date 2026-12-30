"""Exact projection checks. Optional numerical() uses NumPy and SciPy."""
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, prod
from random import Random


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def multiply(a, b):
    cols = list(zip(*b))
    return [[dot(row, col) for col in cols] for row in a]


def frobenius(a, b):
    return sum(dot(x, y) for x, y in zip(a, b))


def polarization(n, vectors):
    # Extract the two middle coefficients by finite differences.
    def terms(x, y):
        return [(1, tuple(a + b for a, b in zip(x, y))),
                (1, tuple(a - b for a, b in zip(x, y))), (-2, x), (-2, y)]

    def kernel(x, y):
        t, r = dot(x, y), dot(x, x) * dot(y, y)
        return t**4 - F(6, n+4)*t*t*r + F(3, (n+2)*(n+4))*r*r

    def polar(a, b, c, d):
        return sum(i*j*kernel(x, y) for i, x in terms(a, b)
                   for j, y in terms(c, d)) / 144

    def centered(x):
        return [[a*b - (i == j)*F(dot(x, x), n) for j, b in enumerate(x)]
                for i, a in enumerate(x)]

    z = [centered(x) for x in vectors]
    pairs = {(i, j): multiply(z[i], z[j]) for i, j in permutations(range(4), 2)}
    lhs = double = cycle = 0
    for i, j, k, l in permutations(range(4)):
        lhs += polar(vectors[i], vectors[j], vectors[k], vectors[l])
        double += frobenius(z[i], z[j])*frobenius(z[k], z[l])
        cycle += frobenius(pairs[j, i], pairs[k, l])
    assert lhs == ((F(1, 3) + F(4, 3*(n+2)*(n+4)))*double
                   + (F(2, 3) - F(8, 3*(n+4)))*cycle)


def moment(n, d):
    return F(prod(range(1, d, 2)), prod(range(n, n+d, 2))) if d % 2 == 0 else F(0)


def harmonic(n, d):
    # Monic polynomial from the complex null-vector integral.
    co = [F(0)] * (d+1)
    for k in range(d//2 + 1):
        a = (-1)**k * comb(d, 2*k) * moment(n-1, 2*k)
        for j in range(k+1):
            co[d-2*k+2*j] += a * (-1)**j * comb(k, j)
    return [x/co[-1] for x in co]


def walk_check(n):
    co = harmonic(n, 6)
    for k in range(6):
        assert sum(a*moment(n, i+k) for i, a in enumerate(co)) == 0
    v = sum(a*moment(n, i+6) for i, a in enumerate(co))
    dim = comb(n+5, 6) - comb(n+3, 4)
    assert v == sum(co)**2 / dim
    # In a six-step trace with both labels visiting three times,
    # adjacent equal labels reduce the degree. Integrate every word.
    s = 0
    for word in product((0, 1), repeat=6):
        t = sum(a != b for a, b in zip(word, word[1:] + word[:1]))
        s += sum(a*moment(n, t+i) for i, a in enumerate(co))
    assert s == 2*v
    # h = Re (x1 + i x2)^4, b = Re (x1 + i x2)^2 (y1 + i y2)^2.
    # Uniform planar phases give a factor 1/2 for both squared norms.
    def radial(k):
        return sum(comb(k, j)*F(prod(range(1, 2*j, 2))*prod(range(1, 2*(k-j), 2)),
                                prod(range(n, n+2*k, 2))) for j in range(k+1))
    assert radial(4)/(2*radial(2)**2) == F(3*n*(n+2), (n+4)*(n+6))


def triangle_check(n, m):
    # Build the trace-free fourth tensor in ambient coordinates, including
    # the redundant direction in the centered case.
    p = [[int(i == j) - F(m-n, m) for j in range(m)] for i in range(m)]
    v = list(product(range(m), repeat=2))
    t = [[sum(p[i][s]*p[j][s]*p[k][s]*p[l][s] for s in range(m))
          - F(n, m*(n+2))*(p[i][j]*p[k][l]+p[i][k]*p[j][l]+p[i][l]*p[j][k])
          for k, l in v] for i, j in v]
    assert all(sum(row[i*(m+1)] for i in range(m)) == 0 for row in t)
    # Compress symmetric pairs, accounting for multiplicities.
    idx = [a for a, (i, j) in enumerate(v) if i <= j]
    b = [[t[i][j] * (1 if v[j][0] == v[j][1] else 2) for j in idx] for i in idx]
    c = multiply(b, b)
    f = -F(2*n, m*(n+2))
    e = F(n*n - (m-n)**2, m*m) + f
    for k, a in [(2, c), (3, multiply(c, b))]:
        assert sum(row[i] for i, row in enumerate(a)) == (
            (m-1)*e**k + (n*(n+1)//2 - m)*f**k)


def exact():
    words = set(permutations("aabbcc"))
    assert len(words) == 90
    valid = [w for w in words if all(i != j for i, j in zip(w, w[1:]+w[:1]))]
    assert len(valid) == 24
    for w in valid:
        edges = [frozenset((i, j)) for i, j in zip(w, w[1:]+w[:1])]
        assert sorted(edges.count(e) for e in set(edges)) == [2, 2, 2]
    cubes = ["".join(w) for w in product(["ab", "bc", "ca"], repeat=3)]
    assert sum(w.count("a") == w.count("b") == 3 for w in cubes) == 1
    assert sum(all(w.count(i) == 2 for i in "abc") for w in cubes) == 6
    rng = Random(260123)
    for n in (3, 4, 5, 6, 8, 9):
        for _ in range(5):
            vectors = [tuple(rng.randint(-3, 3) for _ in range(n)) for _ in range(4)]
            polarization(n, vectors)
    for n in (3, 4, 5, 6, 7):
        for m in (n, n+1):
            triangle_check(n, m)
    for n in (3, 4, 5, 6, 7, 8, 10, 23, 48, 101, 1000):
        walk_check(n)
    print("Reflection proof: 30 polarized quartics, 10 triangle tensors, 704 sixth walks")


def cubature():
    """Direct integrals of the trace witnesses against harmonic products on (S^2)^3."""
    import numpy as np
    from scipy.special import eval_legendre

    z, weight = np.polynomial.legendre.leggauss(7)
    z = np.repeat(z, 13)
    weight = np.repeat(weight / 26, 13)
    az = np.tile(np.arange(13)*2*np.pi/13, 7)
    radius = np.sqrt(1-z*z)
    x = np.stack((z, radius*np.cos(az), radius*np.sin(az)), axis=1)
    gram = x @ x.T
    a, b, c = gram[:, :, None], gram[:, None, :], gram[None, :, :]
    # C = I + E. Use the three roots of t^3 - s t - h for E
    # through their power sums, independently of cyclic word counts.
    s = a*a + b*b + c*c
    h = 2*a*b*c
    tr6 = 3 + 30*s + 60*h + 30*s*s + 30*s*h + 2*s**3 + 3*h*h
    cube = (s-1)**3
    q = weight*eval_legendre(6, z)
    pair = q[:, None, None]*q[None, :, None]*weight[None, None, :]
    pair_mass = 16/(231*13**2)
    for stat, count in [(tr6, 2), (cube, 1)]:
        np.testing.assert_allclose((stat*pair).sum(), count*pair_mass, rtol=1e-9)
    for m in (3, 4):
        axes = np.eye(3) if m == 3 else np.array(
            [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])/2
        z4 = weight*(((x @ axes.T)**4).sum(axis=1)-9/(5*m))
        triple = z4[:, None, None]*z4[None, :, None]*z4[None, None, :]
        f3 = F(6, 25) if m == 3 else F(-3, 100)
        triple_mass = float(f3*F(24, 3*5*7*9)**3)
        for stat, count in [(tr6, 24), (cube, 6)]:
            np.testing.assert_allclose((stat*triple).sum(), count*triple_mass, rtol=1e-9)
    print("Six trace pairings checked by 91^3 product cubature")


def numerical():
    import numpy as np
    from scipy.special import eval_gegenbauer

    cubature()
    rng = np.random.default_rng(20261230)
    for n in (3, 8, 32, 128, None):
        out = []
        for _ in range(64):
            if n is None:
                h = np.triu(rng.normal(size=(512, 3, 3)), 1)
                gram = h + h.transpose(0, 2, 1)
            else:
                x = rng.normal(size=(512, n, 3))
                x /= np.linalg.norm(x, axis=1, keepdims=True)
                gram = x.transpose(0, 2, 1) @ x
            b = np.linalg.eigh(gram)[1][:, :, -1:]
            r = np.eye(3) - 2*b @ b.transpose(0, 2, 1)
            if n is None:
                out.append((r**4).sum(axis=(1, 2))[:, None]/3)
                continue
            y = x @ r
            left = x @ b
            left /= np.linalg.norm(left, axis=1, keepdims=True)
            np.testing.assert_allclose(y, x-2*left@(left.transpose(0, 2, 1)@x), atol=1e-12)
            np.testing.assert_allclose(y.transpose(0, 2, 1)@y, gram, atol=1e-12)
            t = x.transpose(0, 2, 1) @ y
            # One independent sample per triple, averaging the three rows.
            def average(a):
                return a.sum(axis=(1, 2))/3
            def corr(degree):
                alpha = (n-2)/2
                return average(eval_gegenbauer(degree, alpha, t) /
                               eval_gegenbauer(degree, alpha, 1))
            s = t*t
            bound = average(s*s + 2*s*(1-s)/(n-1) + 3*(1-s)**2/(n*n-1))
            table = np.stack([corr(d) for d in (4, 6, 20)] + [bound], axis=1)
            assert np.all(np.abs(table[:, :-1]) <= table[:, -1:] + 1e-10)
            # Quadratic conservation applies to the sum after expectation.
            np.testing.assert_allclose(corr(2), (n*average(gram**2)-3)/(n-1), atol=1e-12)
            out.append(table)
        values = np.concatenate(out)
        print(n or "limit", " ".join(f"{a:.5f} ({s:.5f})" for a, s in
              zip(values.mean(axis=0), values.std(axis=0, ddof=1)/np.sqrt(len(values)))))


if __name__ == "__main__":
    exact()
