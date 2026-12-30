"""Exact endpoint checks for the direct symplectic integral and weighted wave."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import factorial

from check_ordered import mm, pfaffians, rising, transpose


def laguerre(m, d):
    return [(-1)**k*rising(d+k+1, m-k)/(factorial(k)*factorial(m-k)) for k in range(m+1)]


def inverse(a):
    rows = [list(row)+[Q(i == j) for j in range(len(a))] for i, row in enumerate(a)]
    for i in range(len(rows)):
        j = next(k for k in range(i, len(rows)) if rows[k][i])
        rows[i], rows[j] = rows[j], rows[i]
        rows[i] = [v/rows[i][i] for v in rows[i]]
        for k, row in enumerate(rows):
            if k != i and row[i]:
                rows[k] = [x-row[i]*y for x, y in zip(row, rows[i], strict=True)]
    return [row[len(rows):] for row in rows]


def direct_pairs(n, alpha):
    # Normalize T by Gamma(alpha+1). Compute in monomials before changing basis.
    ids = range(2*n)
    d = alpha-1
    mono = [[(j-i)*rising(alpha+1, i+j-1) if i != j else Q(0) for j in ids] for i in ids]
    basis = [laguerre(i, d)+[Q(0)]*(2*n-1-i) for i in ids]
    t = mm(mm(basis, mono), transpose(basis))
    s = [[Q(0)]*(2*n+1) for i in ids]
    for i in ids:
        for j in ids:
            expected = (i-j)*rising(alpha+1, i)/factorial(i) if j == i+1 else (
                rising(alpha+1, j)/factorial(j) if j == i-1 else Q(0))
            assert t[i][j] == expected
        if i:
            s[i][i-1] = -(i+d)/2
        s[i][i+1] = Q(i+1, 2)
        p = basis[i]+[Q(0)]
        actual = [(alpha/2+k)*x-(p[k-1]/2 if k else 0) for k, x in enumerate(p)]
        extended = [row+[Q(0)] for row in basis]+[laguerre(2*n, d)]
        assert mm([s[i]], extended)[0] == actual
    # Compare S^t T^-1 S, opposite in sign to the ordered matrix.
    contracted = mm(mm(transpose(s), inverse(t)), s)
    target = [[Q(0)]*(2*n+1) for _ in range(2*n+1)]
    for i in ids:
        v = factorial(i+1)/(4*rising(alpha+1, i-1)) if i else alpha/4
        target[i][i+1], target[i+1][i] = v, -v
    assert contracted == target


def weighted(m, d):
    # Normalize the polynomial on both sides by the same nonzero gamma factor.
    eta = (d+1)/2
    ell = 2*(m+eta)
    p = laguerre(m, d)
    direct = [Q(0)]*(m+1)
    for k, x in enumerate(p):
        term = (-1)**m*2**k*x*rising(eta+1, k)
        for j in range(m-k+1):
            direct[j] += term*(-1)**j*rising(m-k-j+1, j)/factorial(j)
    # Product moments after clearing the factor (1-rho^2)^(-ell/2).
    poly = [Q(0)]*(m+1)
    j = m//2
    poly[m % 2] = (2*rising(eta+1, j) if m % 2 else rising(eta+1, j-1))/factorial(j)
    for i in range(m % 2, m-1, 2):
        poly[i+2] = poly[i]*(m-i)*(m+d-i)/((i+1)*(i+2))
    result = [(ell/2-i)*x+(i+1)*y for i, (x, y) in enumerate(zip(poly, poly[1:]+[0]))]
    assert direct == result
    # Independent X^2 V^2 integration, normalized by Gamma(d+2) and the wave constant.
    moments = [rising(d+2, i) for i in range(2*m+1)]
    norm = sum(x*y*moments[i+j] for i, x in enumerate(p) for j, y in enumerate(p))
    assert norm == ell*rising(d+2, m-1)/factorial(m)
    if d == -1:
        # Ordinary integral of V with constant polynomial term identically zero.
        assert p[0] == 0
        ordinary = (-1)**m*m*sum(p[k]*2**k*factorial(k-1) for k in range(1, m+1))
        assert ordinary == 1-(-1)**m
        assert 1+(-1)**m-ordinary == 2*(-1)**m


def overlaps(alpha, cut):
    # Keep Gamma(alpha+1,cut) and cut^(alpha+1) exp(-cut) as two formal scalars.
    ids = range(12)
    q = [laguerre(i, alpha)+[Q(0)]*(len(ids)-i-1) for i in ids]
    v = [sum(x*cut**k for k, x in enumerate(row)) for row in q]
    dv = [sum(k*x*cut**k for k, x in enumerate(row)) for row in q]
    for mass, boundary in ((1, 0), (0, 1)):
        moments = [Q(mass)]
        for i in range(2*len(ids)-2):
            moments.append((alpha+1+i)*moments[-1]+boundary*cut**i)
        gram = mm(mm(q, [[moments[i+j] for j in ids] for i in ids]), transpose(q))
        for i in ids[1:]:
            for j in range(i):
                assert (i-j)*gram[i][j]*cut == boundary*(dv[i]*v[j]-v[i]*dv[j])
            assert i*gram[i][i] == ((i+alpha)*gram[i-1][i-1]-gram[i][i-1]
                                     -boundary*v[i]*v[i-1])


def signs(n, u):
    # g_i(x)=(1-x)^(i+1) on [0,1]. Check the whole ordered identity.
    ids = tuple(range(2*n))
    t = [[Q(i-j, i+j+2) for j in ids] for i in ids]
    sub = [[t[i][j]*u**(i+j+2) for j in ids] for i in ids]
    inv = inverse(t)
    kernel = [[-(i+1)*(j+1)*inv[i][j] for j in ids] for i in ids]
    pf = pfaffians(kernel)

    @lru_cache(None)
    def ordered(cols):
        # Integrated determinant of monomials on 0<y_1<...<y_p<1.
        if not cols:
            return Q(1)
        return sum((-1)**(len(cols)+i+1)*ordered(cols[:i]+cols[i+1:])
                   for i in range(len(cols)))/(sum(cols)+len(cols))

    terms = [sum(pf(c)*ordered(c)*u**(sum(c)+len(c)) for c in combinations(ids, 2*r))
             for r in range(n+1)]
    assert terms[1] < 0 and terms[-1] != 0
    mass = pfaffians(t)(ids)
    for k in range(n+2):
        v = Q(k-1, 2)
        tilted = [[t[i][j]-v*sub[i][j] for j in ids] for i in ids]
        assert sum(x*v**r for r, x in enumerate(terms))*mass == pfaffians(tilted)(ids)


def run():
    alphas = [Q(-999, 1000), Q(-3, 4), Q(-1, 23), Q(0), Q(1, 10), Q(1), Q(13, 3), Q(6401)]
    for a in alphas:
        for cut in (Q(1, 4), Q(5), Q(8000)):
            overlaps(a, cut)
        for n in range(1, 7):
            direct_pairs(n, a)
        for m in range(1, 20):
            weighted(m, a-1)
    print("48 confluent contractions and 152 weighted transforms and norms passed")
    print("19 unweighted endpoint corrections and 48 incomplete Gram matrices passed")
    for n in range(1, 7):
        for u in (Q(1, 3), Q(3, 4), Q(1)):
            signs(n, u)
    print("18 unsquared ordered polynomial identities passed")


if __name__ == "__main__":
    run()
