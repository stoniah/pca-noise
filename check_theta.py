"""Rational checks of switching masses, spectral order and generic separation."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod

from theta import theta_bound, theta_masses


def raw_classes():
    # Raw signs on 2 by 4, with fair, deterministic, and interior biases.
    for biases in ([Q(i, 8) for i in range(1, 9)], [Q(1)]*8,
                   [Q(0)]*8, [Q(1, 3)]*8, [Q(1), Q(0), Q(1, 2), Q(1)]*2):
        law = Counter()
        for signs in product((1, -1), repeat=8):
            t = [signs[i] * signs[i+4] for i in range(4)]
            key = tuple(x*t[0] for x in t)
            law[key] += prod((1+s*b)/2 for s, b in zip(signs, biases))
        path = [biases[i]*biases[i+4] for i in range(4)]
        assert theta_masses(path) == dict(law)
        # One extra fair cycle repeats every class twice.
        masses = sorted([mass/2 for mass in law.values()] * 2, reverse=True)
        for k in range(17):
            assert theta_bound(4, path, Q(k, 16)) == sum(masses[:k])
    # Eight paths with equal product biases. Top six out of 128 classes.
    p = Q(29, 50)
    expected = p**8 + (1-p)**8 + 5*(p**7*(1-p)+p*(1-p)**7)
    assert theta_bound(7, [Q(4, 25)]*8, Q(1, 20)) == expected
    print("Path class masses and all 85 repeated-grid comparisons passed")


def entries(length):
    # First diagonal and corner of the inverse of I - A_path.
    # Determinants of the tridiagonal matrix obey a two-term recurrence.
    n = length - 1
    prev, det = Q(1), Q(1)
    for _ in range(2, n+1):
        prev, det = det, det - prev/16
    return prev/det, Q(1, 4)**(n-1)/det


def pencil(lengths, coeffs, signs, eps):
    """Congruence by diag(P,R,1,...) clears the endpoint square roots.
    Return diagonal multipliers of lambda and the weighted adjacency.
    """
    n = 2 + sum(length-1 for length in lengths)
    diag = [Q(0), Q(0)] + [Q(1)]*(n-2)
    a = [[Q(0)]*n for _ in range(n)]
    start = 2
    for i, (length, c, t) in enumerate(zip(lengths, coeffs, signs)):
        if length == 1:
            a[0][1] = a[1][0] = t*c*eps**2
            continue
        p, q = entries(length)
        u = 1 if i == 0 else (eps**2*c/q if i == 1 else eps)
        v = eps**2*c/(q*u)
        diag[0] += p*u*u
        diag[1] += p*v*v
        end = start + length-2
        a[0][start] = a[start][0] = u
        a[1][end] = a[end][1] = t*v
        for j in range(start, end):
            a[j][j+1] = a[j+1][j] = Q(1, 4)
        start = end+1
    return diag, a


def below(diag, adjacency, cutoff):
    # Test positive definiteness on the full matrix with endpoints first.
    # This avoids using the proof's two-by-two limit or numerical eigensolvers.
    mat = [[cutoff*diag[i] if i == j else -x for j, x in enumerate(row)]
           for i, row in enumerate(adjacency)]
    for k, row in enumerate(mat):
        if row[k] <= 0:
            return False
        for i in range(k+1, len(mat)):
            if mat[i][k]:
                scale = mat[i][k]/row[k]
                for j in range(k+1, len(mat)):
                    if row[j]:
                        mat[i][j] -= scale*row[j]
    return True


def check_order():
    eps = Q(1, 10**8)
    for lengths in [(2, 2, 2, 2), (2, 4, 6, 2), (3, 5, 3, 1), (5, 3, 3, 7)]:
        coeffs = [1, 2, 4, 8]
        # Odds 2^c give log odds proportional to c exactly.
        biases = [Q(2**c-1, 2**c+1) for c in coeffs]
        law = theta_masses(biases)
        assert len(set(law.values())) == 8
        upper = Q(1)
        for signs in sorted(law, key=law.get):
            data = pencil(lengths, coeffs, signs, eps)
            lo, hi = Q(1), 1 + 100*eps**2
            assert not below(*data, lo) and below(*data, hi)
            for _ in range(14):
                middle = (hi+lo)/2
                if below(*data, middle):
                    hi = middle
                else:
                    lo = middle
            assert lo > upper
            upper = hi
    print("Strict ordering certified for 32 path classes on four supports")


def char_poly(x):
    # det(tI - X X^T), coefficients in ascending order.
    (a,b,c), (_,d,e), (_,_,f) = [
        [sum(p*q for p,q in zip(row,col)) for col in x] for row in x
    ]
    det = a*d*f + 2*b*c*e - a*e*e - d*c*c - f*b*b
    return list(map(Q, [-det, a*d+a*f+d*f-b*b-c*c-e*e, -a-d-f, 1]))


def coprime(a, b):
    while b:
        rest = a[:]
        while len(rest) >= len(b):
            factor = rest[-1]/b[-1]
            for i, value in enumerate(reversed(b)):
                rest[-1-i] -= factor*value
            while rest and not rest[-1]:
                rest.pop()
        a, b = b, rest
    return len(a) == 1


def check_spectra():
    polys = []
    for a,b,c,d in product((1,-1), repeat=4):
        x = [[2,3,5], [7,11*a,13*b], [17,19*c,23*d]]
        polys.append(char_poly(x))
    assert all(f[0] != 0 for f in polys)
    assert all(coprime(f, g) for f,g in combinations(polys,2))
    print("All 120 pairs on the weighted 3 by 3 example have disjoint spectra")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    raw_classes()
    check_order()
    check_spectra()
