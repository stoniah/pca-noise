"""Exact controls for gram-score.md. No third-party dependencies."""
from fractions import Fraction as Q
from itertools import product, permutations
from math import prod


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def quad(x, s, y):
    return dot(x, [dot(row, y) for row in s])


def unit(n, i):
    return [int(i == j) for j in range(n)]


def score(a, w, kernel, eta):
    # The two square roots of c on each index have already been multiplied.
    n, m = len(a[0]), len(a)
    links = [(i, j, kernel[i][j]) for i in range(m) for j in range(m) if kernel[i][j]]
    raw = {}
    for slots in product(range(n), repeat=4):
        k, l, p, q = slots
        raw[slots] = sum(t*(eta*a[i][k]*a[i][l]*a[j][p]*a[j][q]
                            + w[i][k]*w[i][l]*w[j][p]*w[j][q]/eta
                            + a[i][k]*a[i][l]*w[j][p]*w[j][q])
                         for i, j, t in links)
    full = {key: sum(raw[k] for k in permutations(key))/24 for key in raw}
    assert sum(x*x for x in full.values()) <= sum(x*x for x in raw.values())
    for seed in range(6):
        s = [[Q((3*i*j+i+j+seed*(i+j+1)) % 11-5, 3) for j in range(n)] for i in range(n)]
        f = [quad(x, s, x) for x in a]
        g = [quad(x, s, x) for x in w]
        cross = sum(t*quad(a[i], s, w[j])**2 for i, j, t in links)
        predicted = eta*quad(f, kernel, f)+quad(g, kernel, g)/eta+quad(f, kernel, g)
        predicted += 2*(cross+sum(t*(eta*quad(a[i], s, a[j])**2
                                     + quad(w[i], s, w[j])**2/eta)
                                  for i, j, t in links))
        actual = sum(t*s[i][j]*s[k][l] for (i, j, k, l), t in full.items())
        assert 3*actual == predicted and 3*actual >= 2*cross
    return full


def gauss(t):
    # Independent monomial integration for variances (1,4,9).
    n = 3
    scale = [1, 2, 3]
    lam = Q(sum(x*x for x in scale), n)
    diag = [x*x-lam for x in scale]
    psi = sum(t[i, i, j, j]*diag[i]*diag[j] for i, j in product(range(n), repeat=2))
    norm = sum(x*x for x in t.values())
    contract = [[sum(t[i, j, k, k]*diag[k] for k in range(n)) for j in range(n)]
                for i in range(n)]
    assert sum(x*x for row in contract for x in row)**2 <= norm*psi**2
    # Polynomial in independent standard normals, integrated monomial by monomial.
    def key(*indices):
        return tuple(indices.count(i) for i in range(n))
    def moment(powers):
        if any(i % 2 for i in powers):
            return 0
        return prod(prod(range(1, i, 2)) for i in powers)
    for plug in (False, True):
        linear = {key(i, i): Q(scale[i]**2, n) for i in range(n)} if plug else {key(): lam}
        poly = {}

        def add(d, b):
            poly[d] = poly.get(d, 0)+b

        for (i, j, k, l), z in t.items():
            add(key(i, j, k, l), z*scale[i]*scale[j]*scale[k]*scale[l])
            if i == j:
                for p, h in linear.items():
                    add(tuple(x+y for x, y in zip(p, key(k, l))), -6*z*h*scale[k]*scale[l])
                    if k == l:
                        for q, u in linear.items():
                            add(tuple(x+y for x, y in zip(p, q)), 3*z*h*u)
        mean = sum(b*moment(d) for d, b in poly.items())
        if plug:
            bias = sum(t[i, i, j, j]*(-Q(12, n)*scale[j]**4+Q(6, n*n)*sum(x**4 for x in scale))
                       for i, j in product(range(n), repeat=2))
            assert mean == 3*psi+bias
        else:
            assert mean == 3*psi
            var = sum(b*d*moment(tuple(x+y for x, y in zip(p, q)))
                      for p, b in poly.items() for q, d in poly.items())-mean**2
            assert var == 24*sum(z*z*prod(scale[i]**2 for i in ids) for ids, z in t.items())+72*sum(
                contract[i][j]**2*scale[i]**2*scale[j]**2 for i, j in product(range(n), repeat=2))


def clipped(rows, d):
    p = [[dot(a, b) for b in rows] for a in rows]
    n = len(rows)
    h = [p[i][i] for i in range(n)]
    x = [[sum(v*a*b for a, b, v in zip(l, r, d)) for r in p] for l in p]
    m = sum(q*q for l in x for q in l)
    old = new = value = 0
    for i, j in product(range(n), repeat=2):
        z = (p[i][j]-Q(int(i == j), 2))*(d[i]+d[j])
        old += z*z
        if i == j and h[i] < Q(1, 2):
            z = 0
        new += z*z
        value += z*x[i][j]
    gap = [max(0, 1-2*v) for v in h]
    assert old == 2*m+sum((1-2*b)*v*v for b, v in zip(h, d))
    assert new == old-sum(e*e*v*v for e, v in zip(gap, d))
    assert new <= 2*m+2*sum(e*b*v*v for e, b, v in zip(gap, h, d))
    assert value-sum(gap[i]*x[i][i]*d[i] for i in range(n)) == m


def run():
    tests = gaussian = 0
    for n in (2, 3, 4):
        a = [unit(n, i) for i in range(n)]*2
        # A basis and a repeated basis with unequal masses adding to one.
        c = [Q(1, 3)]*n+[Q(2, 3)]*n
        w = [unit(n, 0)]*n+[[Q(3, 5)*int(j == i)+Q(4, 5)*int(j == (i+1) % n)
                               for j in range(n)] for i in range(n)]
        assert all(dot(x, x) == 1 for x in w)
        for dense in (False, True):
            kernel = [[v*u*dot(x, y)**2 if dense else v*int(i == j)
                       for j, (u, y) in enumerate(zip(c, w))] for i, (v, x) in enumerate(zip(c, w))]
            for eta in (Q(3, 4), Q(2)):
                t = score(a, w, kernel, eta)
                tests += 6
                if n == 3:
                    gauss(t)
                    gaussian += 1
    clips = 0
    for k in (1, 2, 3, 5):
        rows = [[Q(3, 5*k), Q(4, 5*k)]]*(k*k)+[[Q(4, 5), Q(-3, 5)]]
        for j in range(4):
            clipped(rows, [Q((i*i+j*i+1) % 7-3, 2) for i in range(len(rows))])
            clips += 1
    # High overlap alone cannot imply the dense signal for arbitrary w.
    for m in (3, 6, 12):
        w = [[Q(4, 5)]+[Q(3, 5)*int(j == i) for j in range(m)] for i in range(m)]
        pair = sum(dot(x, y)**2*y[i+1]**2 for i, x in enumerate(w) for y in w)
        trace2 = sum(dot(x, y)**4 for x in w for y in w)
        assert pair == Q(9, 25)*m < Q(9, 25)*trace2
    print(f"Gram scores: {tests} tensor contractions, {gaussian} Gaussian moments, "
          f"{clips} clipped reflections and 3 misalignment controls")


if __name__ == "__main__":
    run()
