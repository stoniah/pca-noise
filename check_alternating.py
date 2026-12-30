"""Exact finite comparisons for edge-alternating.md. Standard library only."""
from fractions import Fraction as Q
from itertools import combinations
from math import prod
from random import Random

from check_ordered import border, mm, pfaffians, transpose


def det(columns):
    rows = [list(map(Q, col)) for col in columns]  # transpose leaves det unchanged
    value = 1
    for i, row in enumerate(rows):
        if not row[i]:
            pivot = next((j for j in range(i+1, len(rows)) if rows[j][i]), None)
            if pivot is None:
                return 0
            rows[i], rows[pivot] = rows[pivot], row
            row = rows[i]
            value *= -1
        value *= row[i]
        for other in rows[i+1:]:
            scale = other[i]/row[i]
            for j in range(i, len(rows)):
                other[j] -= scale*row[j]
    return value


def pf(matrix):
    return pfaffians(matrix)(tuple(range(len(matrix))))


def skew(cols):
    return [[sum(x[i]*y[j]-x[j]*y[i] for x, y in combinations(cols, 2))
             for j in range(len(cols[0]))] for i in range(len(cols[0]))]


def inverse(matrix):
    idx = range(len(matrix))
    a = [list(map(Q, row))+[Q(i == j) for j in idx] for i, row in enumerate(matrix)]
    for j in idx:
        k = next(i for i in idx if i >= j and a[i][j])
        a[j], a[k] = a[k], a[j]
        a[j] = [v/a[j][j] for v in a[j]]
        for i in idx:
            if i != j:
                a[i] = [v-a[i][j]*u for v, u in zip(a[i], a[j], strict=True)]
    return [row[len(matrix):] for row in a]


def test_marks(n):
    rng = Random(n)
    sites = range(n+3)
    b = [[rng.randrange(-9, 10) for _ in range(n)] for _ in sites]
    conf = {c: det([b[i] for i in c]) for c in combinations(sites, n)}
    z = sum(conf.values())
    a = list(map(sum, transpose(b)))
    j0 = skew(b)
    base = border(j0, a) if n % 2 else j0
    assert z == pf(base) != 0
    cols = [col+[0] for col in b]+[[0]*n+[1]] if n % 2 else b+[a]
    kernel = mm(mm(cols, inverse(base)), transpose(cols))
    assert kernel == [[-x for x in row] for row in transpose(kernel)]
    minors = pfaffians(kernel)
    coeffs = {}
    for size in range(len(sites)+1):
        for pins in combinations(sites, size):
            subset = pins+(len(sites),) if size % 2 else pins
            coeffs[pins] = minors(subset)
            if size > n:
                assert coeffs[pins] == 0
    failures = 0
    marks = [[0]*len(sites), [1]*len(sites), [-1]*len(sites),
             [0, -1, 1, 3, 0, -2, 1, 5, -4, 2][:len(sites)],
             [Q(2*i-3, i+1) for i in sites]]
    for h in marks:
        direct = sum(weight*prod(1+(-1)**rank*h[i] for rank, i in enumerate(c, 1))
                     for c, weight in conf.items())
        series = sum(value*prod(h[i] for i in pins) for pins, value in coeffs.items())
        assert direct == z*series
        hb = [[h[i]*x for x in b[i]] for i in sites]
        if n % 2:
            hb = [col+[0] for col in hb]+[[0]*n+[1]]
        else:
            hb.append(a)
        delta = skew(hb)
        d = range(len(base))
        assert direct == pf([[base[i][j]-delta[i][j] for j in d] for i in d])
        if n % 2:
            unmarked = border([[j0[i][j]-delta[i][j] for j in range(n)]
                               for i in range(n)], a)
        else:
            without = skew(hb[:-1])
            unmarked = [[j0[i][j]-without[i][j] for j in d] for i in d]
        failures += direct != pf(unmarked)
    assert failures
    return len(marks), failures


def test_polynomials(n):
    x = [23, 16, 12, 9, 5, 2, 0, -3, -7, -13][:n+3]
    sites = range(len(x))
    w = [1+(3*i+2) % 7 for i in sites]
    z, polys = [1], []
    conf = {(): 1}
    for size in range(1, n+1):
        values = [sum(weight*prod(t-x[i] for i in c) for c, weight in conf.items())
                  for t in x]
        conf = {c: prod(w[i] for i in c)*prod(x[i]-x[j] for i, j in combinations(c, 2))
                for c in combinations(sites, size)}
        z.append(sum(conf.values()))
        polys.append([Q(w[i]*values[i], z[-1]) for i in sites])
    assert list(map(sum, polys)) == [1-i % 2 for i in range(n)]
    j0 = skew(transpose(polys))
    for i, j in combinations(range(n), 2):
        assert j0[i][j] == -(i % 2 == 0 and j % 2 == 1)

    masses = {}
    for c, weight in conf.items():
        for size in range(n+1):
            for ranks in combinations(range(n), size):
                pins = tuple(c[r] for r in ranks)
                sign = (-1)**(size+sum(ranks))
                masses[pins] = masses.get(pins, 0)+sign*weight
    kernel = [[sum(p[i]*q[j]-q[i]*p[j] for p, q in zip(polys, polys[1:]))
               for j in sites] for i in sites]
    minors = pfaffians(border(kernel, [-v for v in polys[-1]]))
    for size in range(len(sites)+1):
        for pins in combinations(sites, size):
            subset = pins+(len(sites),) if size % 2 else pins
            assert z[-1]*minors(subset) == masses.get(pins, 0)
    return 2**len(sites)


if __name__ == "__main__":
    results = [test_marks(n) for n in range(1, 8)]
    print("Marked determinants:", sum(a for a, _ in results),
          "changed by removing the update to the border:", sum(b for _, b in results))
    print("Signed subsets in the polynomial basis:", sum(test_polynomials(n) for n in range(1, 8)))
