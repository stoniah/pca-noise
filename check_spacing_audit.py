"""Exact finite checks for spacing-audit.md. Standard library only."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, prod


@lru_cache(None)
def cosine(n, k):
    if k % 2:
        return F(0)
    return prod((F(i+1, n+i) for i in range(0, k, 2)), start=F(1))


def triangle(n):
    """Three columns, integrating every entry of the tangent Gram matrix."""
    @lru_cache(None)
    def moment(powers):
        a, b, c = powers

        # Given x,y, the third cosine is xy + sqrt((1-x^2)(1-y^2)) z,
        # with z a fresh cosine in dimension n-1.
        def part(exponent, j):
            return sum((-1)**i * comb(j, i) * cosine(n, exponent+c-2*j+2*i)
                       for i in range(j+1))

        return sum(comb(c, 2*j)*cosine(n-1, 2*j)*part(a, j)*part(b, j)
                   for j in range(c//2+1))

    zero = (0, 0, 0)
    unit = [tuple(int(i == j) for j in range(3)) for i in range(3)]

    def add(a, b):
        return tuple(x+y for x, y in zip(a, b))

    def drop(a, i):
        return tuple(x-int(i == k) for k, x in enumerate(a))

    # T = 6 xyz - 6 sum x^2/n + 12/n^2.
    terms = [((1, 1, 1), F(6)), (zero, F(12, n*n))]
    terms.extend((add(u, u), F(-6, n)) for u in unit)

    def gram(powers, i, j):
        xy = moment(add(powers, add(unit[i], unit[j])))
        if i == j:
            return 2*(moment(powers)-xy)
        return moment(add(powers, unit[3-i-j]))-xy

    def pairing(test):
        return sum(c*moment(add(term, test)) for term, c in terms)

    count = 0
    for test in product(range(8), repeat=3):
        if sum(test) > 7:
            continue
        grad = sum(c*a*b*gram(add(drop(term, i), drop(test, j)), i, j)
                   for term, c in terms for i, a in enumerate(term) if a
                   for j, b in enumerate(test) if b)
        assert grad == 6*n*pairing(test)
        count += 1
    assert pairing(zero) == pairing((2, 0, 0)) == 0
    v = sum(c*pairing(term) for term, c in terms)
    # Diagonal projection uses three independent copies of centered squares.
    d = F(2, n*(n+2))
    projected = 36*d**3*(n*(1-F(1, n))**3+n*(n-1)*F(-1, n)**3)
    assert projected/v == F(8, (n+2)*(n+4))
    return count


def orientation(y):
    # Fixed Haar-frame witness I-2 vv'/|v|^2, v=(1,2,3).
    q = [[F(int(i == j))-F((i+1)*(j+1), 7) for j in range(3)] for i in range(3)]
    def outer(i, j, l):
        return q[i][l]*q[j][l]

    w = [[sum(y[l]*outer(i, j, l) for l in range(3)) for j in range(3)]
         for i in range(3)]
    # B = D^(-1) W has exactly the normalized roots without square roots.
    b = [[x/w[i][i] for x in row] for i, row in enumerate(w)]
    b2 = [[sum(b[i][l]*b[l][j] for l in range(3)) for j in range(3)]
          for i in range(3)]
    def derivative(l, power):
        return sum(((outer(i, j, l)-outer(i, i, l)*b[i][j])/w[i][i])*power[j][i]
                   for i, j in product(range(3), repeat=2))

    # Jacobian of (tr B^2, tr B^3) in the two free Gaussian roots.
    return 6*(derivative(0, b)*derivative(1, b2)-derivative(1, b)*derivative(0, b2))


def slopes():
    # Differentiate the two polynomials before substituting the edge.
    for r in (F(1, 4), F(2, 3), F(1), F(3, 2), F(4)):
        g, b = r*r, (1+r)**2
        mu, tau = 1+g, 1+3*g+g*g
        a = 1+b/(2*r)
        speeds = (b*b-mu*b, b**3-tau*b-2*mu*(b*b-mu*b))
        deriv = (2*b-mu, 3*b*b-tau-2*mu*(2*b-mu))
        assert deriv[0]-a*speeds[0]/b == 0
        assert deriv[1]-a*speeds[1]/b == 5*b*r/2 != 0
        assert deriv[1] != 5*b*r/2
        assert F(32, 1)/(6*g**3)*(5*b*r/2)**2 == F(100, 3)*(b/g)**2


if __name__ == "__main__":
    assert orientation([3, 2, 1]) < 0 < orientation([6, 5, 1])
    slopes()
    checks = sum(triangle(n) for n in (3, 4, 5, 8, 11, 17, 100))
    print("Spacing audit:", checks, "triangle identities, 5 slopes and opposite orientations")
