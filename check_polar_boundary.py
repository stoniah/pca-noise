"""Exact audits of polar-boundary.md. Run with ordinary Python, no -O."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import factorial, prod

from check_polar import minors, power_counts, series
from polar_boundary import boundary_power, certificate, degree, power_profile


def finite():
    cases = 0
    for q in (3, 5, 7, 11, 13, 17, 19, 23, 31, 47, 101, 1009, 10007):
        d, n, h = degree(q), q**4, q*q-q+1
        # Derive the first switch by minimizing along the unsaturated ray
        # u = d*(H-s), D = (N*s/d)*P_minus. Objective coefficients:
        an = -2*F(h, d)
        bn = F(n+2*h, d)
        ap = 2*F(q-1, d)
        bp = -ap
        size = n-d-1
        linear = -4+d*an*bn+size*ap*bp
        quadratic = 4+d*bn**2+size*bp**2+2*n
        first = F(1, d)/(1+linear/quadratic)
        second = F(1, d)+F(2*q*q, d*n)
        assert F(1, d) < first < second
        for sep in (first/3, F(1, d), first, (first+second)/2,
                    second, F(1, d)+F(3, q**5), F(1, d)+F(4, q**5)):
            b = certificate(q, sep)
            u, s = b.intensity, b.diagonal
            assert 0 < u <= 1 and u/d+s == sep
            eig = (2*u/d, 2*u*(q-1)/d**2+b.positive, -2*u*h/d**2+b.negative)
            assert sum(k*t for k, t in zip((1, size, d), eig)) == n*s
            assert b.negative >= b.positive >= 0
            assert b.minimum == min(eig)+2*s == eig[2]+2*s
            assert b.minimum >= 2*b.edge > 0
            assert (1-u)*(b.minimum-2*b.edge) == 0
            assert b.positive*(eig[1]-eig[2]) == 0
            assert (u < 1) == (sep < first)
            assert (b.positive > 0) == (sep > second)
            norm = eig[0]**2+size*eig[1]**2+d*eig[2]**2
            # Reconstruct the edge by pairing against adjacency.
            assert n*d*b.edge == d*eig[0]+size*(q-1)*eig[1]-d*h*eig[2]
            assert (norm+2*n*s**2)/8 == b.variance
            if sep < first:
                assert s == -linear*sep/quadratic
            # A second scale calculation via homogeneous fourth moments.
            for m in (1, 5, q**6):
                r = m*n
                ridge = F(1, q**6)
                k = eig[0]+2*s+3*ridge
                v = m*b.variance+3*r*(2*ridge*s+ridge**2)/8
                mean = r*k*F(r, r+2)
                square = (64*v+(r*r+8*r)*k*k)*F(r**3, (r+2)*(r+4)*(r+6))
                assert ((mean-r*k)/8, (square-mean**2)/64) == b.null_moments(m)
            cases += 1
    print(cases, "exact polar certificates and", 3*cases, "radial moment checks")


def small_mixture():
    # Four-cycle analogue. Choose a perfect matching uniformly, signs on its
    # two edges, and signs along three orthogonal diagonal contrasts.
    axes = [(1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1)]
    for radius in ((2, 0, 0), (3, 1, 1)):
        draws = []
        order = 6
        for offset in range(2):
            for a, b, *signs in product((-1, 1), repeat=5):
                x = [[0]*4 for _ in range(4)]
                for i in range(4):
                    x[i][i] = sum(t[i]*s*r for t, s, r in zip(axes, signs, radius))
                for i, sign in ((offset, a), (offset+2, b)):
                    x[i][(i+1) % 4] = x[(i+1) % 4][i] = 2*sign
                assert sum(x[i][i] for i in range(4)) == 0
                assert sum(t*t for row in x for t in row) == 16+4*sum(r*r for r in radius)
                draws.append((minors(x), list(power_counts(x, order))))
        polys = Counter()
        for (u, _), (v, _) in product(draws, repeat=2):
            polys[tuple((-1)**j*sum(a*b for a, b in zip(x, y))
                        for j, (x, y) in enumerate(zip(u, v), 1))] += 1
        coeff = [F() for _ in range(order+1)]
        for poly, count in polys.items():
            for j, value in enumerate(series(poly, order)):
                coeff[j] += value*F(count, len(draws)**2)
        for j in range(1, order+1):
            avg = Counter()
            for _, moments in draws:
                avg.update(moments[j])
            numerator = sum(v*v*prod(factorial(i) for i in w)
                            for w, v in avg.items())
            assert F(numerator, (2**j*factorial(j)*len(draws))**2) == coeff[j]
            if j % 2:
                assert not coeff[j]
        # Independent check of the fourth chaos by h_B under the null.
        weight = [[sum(r*r*t[i]*t[j] for r, t in zip(radius, axes)) + 4*((i-j) % 2)
                   for i in range(4)] for j in range(4)]
        assert coeff[2] == F(sum(x*x for row in weight for x in row) +
                             2*sum(weight[i][i]**2 for i in range(4)), 8)
        print(len(draws), "mask and sign choices, even coefficients", *map(str, coeff[2::2]))


def limits():
    args = (.05, 1., 3., 100.)
    assert boundary_power(*args, -1) == boundary_power(*args, 2)
    assert boundary_power(*args, 3) > boundary_power(*args, 2)
    for q in (3, 5, 11, 101, 1009):
        for z in (0, 1, 2, 3):
            assert power_profile(*args, q, F(1, degree(q))+F(z, q**5)) == boundary_power(*args, z)
    assert abs(power_profile(*args, 7, 0)-.05) < 1e-14


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled")
    finite()
    small_mixture()
    limits()
