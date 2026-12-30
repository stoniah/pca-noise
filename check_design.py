"""Exact pair-frame identities and independent scalar checks for frames.md."""
from fractions import Fraction
from itertools import product
from math import sqrt
from statistics import NormalDist


def pair_check(r, s):
    count = 0
    for bit in product((-1, 1), repeat=s-1):
        signs = (1,)+bit
        gram = [[0]*r for _ in range(r)]
        perturb = [[0]*r for _ in range(r)]
        for i in range(s):
            for j in range(i):
                for sign in (-1, 1):
                    coeff = Fraction(sign*(s-1)*signs[i]*signs[j], s)
                    assert abs(coeff) <= 1
                    for a, va in ((i, 1), (j, sign)):
                        for b, vb in ((i, 1), (j, sign)):
                            val = Fraction(va*vb, 2*(s-1))
                            gram[a][b] += val
                            perturb[a][b] += val*coeff
        for i in range(s, r):
            gram[i][i] += 1
        for i in range(r):
            for j in range(r):
                assert gram[i][j] == (i == j)
                target = Fraction(signs[i]*signs[j], s) if i != j and max(i, j) < s else 0
                assert perturb[i][j] == target
        assert sum(t*t for row in perturb for t in row) == Fraction(s-1, s)
        count += 1
    return count


def moments(r):
    # Three-point quadrature integrates all Gaussian polynomials up to degree five.
    # Work in units of sqrt(3) and integrate each squared outer-product entry.
    a = [[0]*r for _ in range(r)]
    trace_four = 0
    for x in product((-1, 0, 1), repeat=r):
        weight = 4**x.count(0)
        trace_four += weight*(3*sum(v*v for v in x))**2
        for i in range(r):
            for j in range(r):
                a[i][j] += weight*9*x[i]**2*x[j]**2
    assert trace_four == r*(r+2)*6**r
    for s in range(1, r+1):
        # Projection onto an s-square symmetric block plus remaining diagonals.
        dim = s*(s+1)//2+r-s
        total = sum(a[i][j] for i in range(r) for j in range(r) if i == j or max(i, j) < s)
        assert total == (r+2*dim)*6**r


def ceiling():
    normal = NormalDist()
    z = normal.inv_cdf(.75)
    c = 4*z*normal.pdf(z)
    # Split the integral at the kink.
    integral = 0.
    for left, right in ((0., z), (z, 10.)):
        step = (right-left)/20000
        for i in range(20000):
            x = left+(i+.5)*step
            integral += 2*abs(x*x-z*z)*normal.pdf(x)*step
    assert abs(integral-c) < 1.e-8
    assert abs(c/sqrt(c**2+(1-c**2))-c) < 1.e-14
    return c, 1/(1-c*c)


if __name__ == "__main__":
    total = sum(pair_check(r, s) for r in range(2, 9) for s in range(2, r+1))
    for r in range(1, 8):
        moments(r)
    print("Pair witnesses:", total, "Gaussian trace identities through rank 7")
    print("Universal ceiling and Haar saturation ratio:", ceiling())
