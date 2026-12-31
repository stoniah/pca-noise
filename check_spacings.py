"""Exact finite checks for edge-spacings.md, using the standard library."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial


def angular(n, a, q):
    # For p=2, write x=|cos|. Omit the common density and scale constants.
    # Integrate x^t V^q using (1-x)^(m-aq) (1+x)^m, m=(n-3)/2.
    m = (n-3)//2
    assert n % 2 and m >= a*q

    def integral(t):
        return sum(comb(m, i)*Q(factorial(i+q+t)*factorial(m-a*q),
                                 factorial(i+q+t+m-a*q+1))
                   for i in range(m+1))

    z, first, second = map(integral, range(3))
    lhs = n*second-z  # S/k
    # M_1=x(1-x^2), M_2=-x(1-x^2), G proportional to 2x.
    gap_term = q*(z-second)
    denominator_term = a*q*(first+second)
    assert lhs == gap_term+denominator_term
    assert (lhs == gap_term) == (a == 0)


def projection():
    # Exhaustive relative signs. Fix the first column and first row.
    u = [[Q(t, 3) for t in col] for col in [(1, 2, 2), (2, 1, 2),
                                            (2, 2, 1), (2, 1, 2)]]
    n, p = len(u[0]), len(u)
    assert all(sum(x*x for x in col) == 1 for col in u)
    pairs = list(combinations(range(p), 2))
    k2 = Q(n+2, 2*(n-1)*len(pairs))
    total = Q(0)
    count = 0
    for bits in product((-1, 1), repeat=(p-1)*(n-1)):
        signs = iter(bits)
        cols = [[val*(next(signs) if i*j else 1) for i, val in enumerate(col)]
                for j, col in enumerate(u)]
        total += sum(n*sum(x*y for x, y in zip(cols[j], cols[l]))**2-1
                     for j, l in pairs)
        count += 1
    square_score = sum(n*sum((x*y)**2 for x, y in zip(u[j], u[l]))-1
                       for j, l in pairs)
    assert k2*total/count == k2*square_score != 0
    assert count == 64

    # Integrate each pair over a common Haar rotation independently of
    # sign enumeration. E_O sum_i (Ou)_i^2 (Ov)_i^2 = (1+2*cos^2)/(n+2).
    for j, l in pairs:
        dot2 = sum(x*y for x, y in zip(u[j], u[l]))**2
        rotated = n*(1+2*dot2)/(n+2)-1
        assert rotated == Q(2, n+2)*(n*dot2-1)


def three_roots():
    # Gram with C01=C02=x and C12=z. Differentiate its explicit roots
    # along the sphere gradient of S/(4nk) = (sum_{i<j} Cij^2)/4 + const.
    x, z = Q(1, 6), Q(7, 12)
    c = [[1, x, x], [x, 1, z], [x, z, 1]]
    pairs = list(combinations(range(3), 2))

    def gram_gradient(e, f):
        # At a shared column j the tangent vectors are the other two
        # columns projected perpendicular to j.
        value = Q(0)
        for j in set(e).intersection(f):
            i, l = sum(e)-j, sum(f)-j
            value += c[i][l]-c[i][j]*c[j][l]
        return value

    dx, dx2, dz = (sum(c[i][j]*gram_gradient(e, (i, j))/2
                       for i, j in pairs) for e in pairs)
    assert dx == dx2
    disc = Q(3, 4)
    assert disc**2 == z*z+8*x*x
    dd = (z*dz+8*x*dx)/disc
    roots = [1+(z+disc)/2, 1+(z-disc)/2, 1-z]
    speeds = [(dz+dd)/2, (dz-dd)/2, -dz]
    r = [sum(t*t for t in row) for row in c]
    assert r[0] != r[1] and sum(speeds) == 0
    for y, speed, w in zip(roots, speeds, [(1, 2, 2), (-4, 1, 1), (0, 1, -1)]):
        assert [sum(t*s for t, s in zip(row, w)) for row in c] == [y*s for s in w]
        compressed = sum(t*s*s for t, s in zip(r, w))/sum(s*s for s in w)
        assert speed == y*(y-compressed)
        assert speed != y*(y-sum(r)/3)


def slopes():
    # Difference quotient of M(x)=x(x-mu) at the edge, including the
    # derivative of the random denominator in a normalized gap.
    for r in [Q(1, 3), Q(1), Q(5, 2)]:
        b, mu = (1+r)**2, 1+r*r
        neutral = 1+b/(2*r)
        for t in [Q(1, 10), Q(1, 31)]:
            x, y = b+t, b-t
            m = lambda z: z*(z-mu)
            slope = (m(x)-m(y))/(x-y)
            assert slope == b+2*r
            assert slope-m(b)/b == b
            assert slope-neutral*m(b)/b == 0
            assert slope-neutral*m(y)/y == neutral*t != 0


if __name__ == "__main__":
    for power in range(4):
        for moment in (1, 2, 3):
            for extra in (2, 5, 11):
                angular(3+2*(power*moment+extra), power, moment)
    projection()
    three_roots()
    slopes()
    print("Spacing checks passed (36 exact angular identities, 64 flips, three roots, slopes).")
