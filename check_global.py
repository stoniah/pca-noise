"""Exact checks for edge-global.md. No matrix eigenvalue library required."""
from fractions import Fraction as Q
from math import comb, factorial
from itertools import product


def det(a):
    rows = [list(map(Q, r)) for r in a]
    value = 1
    for i, row in enumerate(rows):
        if not row[i]:
            for j in range(i + 1, len(rows)):
                if rows[j][i]:
                    rows[i], rows[j] = rows[j], row
                    value = -value
                    row = rows[i]
                    break
            else:
                return Q(0)
        value *= row[i]
        for other in rows[i + 1:]:
            q = other[i] / row[i]
            for k in range(i + 1, len(row)):
                other[k] -= q * row[k]
    return value


def tails(k, rate=Q(1, 2)):
    """Polynomial multiplying exp(-rate*x) in the tail integral of x^k exp(-rate*x)."""
    return [Q(factorial(k), factorial(j)) / rate**(k+1-j) for j in range(k+1)]


def moments(d, x, z, rate=Q(1, 2)):
    # z represents exp(-rate*x) and may be treated as an indeterminate.
    return [z * sum(c*x**j for j, c in enumerate(tails(i, rate))) for i in range(d)]


def ordered(p, a, x, z):
    """de Bruijn determinant with weights x^(a+i) exp(-x/2) on [0,x]."""
    d = p+a
    one = [v-w for v, w in zip(moments(d, 0, 1), moments(d, x, z))]
    two = [v-w for v, w in zip(moments(2*d, 0, 1, Q(1)), moments(2*d, x, z*z, Q(1)))]

    def entry(i, j):
        r = tails(i)
        return r[0]*one[j] - sum(c*two[k+j] for k, c in enumerate(r))

    return det([[entry(i, j)-entry(j, i) for j in range(a, d)] for i in range(a, d)])


def laguerre(k, alpha, offset, d):
    result = [Q(0)]*d
    for j in range(k+1):
        v = Q((-1)**j * comb(k+alpha, k-j), factorial(j))
        if v:
            assert 0 <= j+offset < d
            result[j+offset] = v
    return result


def multiply(a, b):
    return sum(u*v for u, v in zip(a, b, strict=True))


def primitive(f):
    out = [Q(0)]*len(f)
    for k, c in enumerate(f):
        for j, t in enumerate(tails(k)):
            out[j] += c*t
    return out


def sheared(p, a, x, z, *, boundary=True):
    """Finite determinant after the triangular operation. Here alpha = 2a."""
    d = p+a
    # Absorb the product of the normalization constants in psi.
    f = laguerre(p, 2*a-1, a-1, d)
    scale = -Q(factorial(p), 2*factorial(p+2*a-1))
    g = [scale*c for c in laguerre(p-1, 2*a+1, a, d)]
    tf, tg = primitive(f), primitive(g)
    beta = tf[0]/2
    assert not tg[0]
    if not a:
        assert beta == 0
        if boundary:
            beta += Q(1, p)
    else:
        assert beta == Q(2**a*factorial(p//2+a-1), 2*factorial(p//2))

    # Coefficient matrices in the basis x^i exp(-x/2). The constant in
    # the second variable of S is kept separate.
    basis = [laguerre(j, 2*a, a, d) for j in range(p)]
    h = [Q(factorial(j), factorial(j+2*a)) for j in range(p)]
    q = [[sum(w*u[i]*u[j] for w, u in zip(h, basis)) for j in range(d)] for i in range(d)]
    s = [[q[i][j]-g[i]*tf[j] for j in range(d)] for i in range(d)]

    def neg_derivative(row, j):
        return row[j]/2 - ((j+1)*row[j+1] if j+1 < d else 0)

    D = [[neg_derivative(row, j) for j in range(d)] for row in s]
    for i, j in product(range(d), repeat=2):
        assert D[i][j] == -D[j][i]
        assert neg_derivative(q[i], j)+neg_derivative(q[j], i) == f[i]*g[j]+g[i]*f[j]

    m = moments(d, x, z)
    w = moments(2*d, x, z*z, Q(1))
    rows = []
    for i in range(d):
        rows.append([int(i == j)-multiply(s[i], w[j:j+d])-beta*g[i]*m[j]
                     for j in range(d)] + [-multiply(D[i], m)])
    rows.append([m[j]/2-beta*multiply(tg, w[j:j+d]) for j in range(d)]
                + [1-beta*multiply(g, m)])
    return det(rows)


def differential():
    # Factor out x^((d-1)/2)*exp(-x/2). Evaluate the claimed ODE before
    # rescaling, with independent exact monomial derivatives.
    cases = 0
    for k, d in product((1, 2, 3, 8, 15, 20), (0, 1, 2, 3, 7, 24)):
        coeff = laguerre(k, d, 0, k+1)
        for x in (Q(1, 10), Q(4), Q(13, 2), Q(44)):
            u = ux = uxx = Q(0)
            for i, c in enumerate(coeff):
                r = Q(d-1, 2)+i
                u += c*x**i
                ux += c*x**i*(r/x-Q(1, 2))
                uxx += c*x**i*(r*(r-1)/x**2-r/x+Q(1, 4))
            center = 2*k+d+1
            radius_sq = (2*k+1)*(2*k+2*d+1)
            assert 4*x*x*uxx+8*x*ux == ((x-center)**2-radius_sq-1)*u
            cases += 1
    print(cases, "Laguerre equation evaluations passed")


def exact():
    differential()
    assert Q(5, 6)+Q(1, 3) == Q(7, 6) < Q(5, 6)+Q(11, 30) == Q(6, 5) < Q(4, 3)
    assert Q(10, 3)+Q(11, 30) == Q(37, 10)
    count = 0
    for p, a in product((2, 4, 6, 8), range(4)):
        normalizer = ordered(p, a, 0, 0)
        assert normalizer > 0
        for x, z in ((0, 1), (0, 0), (1, Q(3, 5)), (3, Q(2, 9)), (8, Q(1, 50))):
            assert sheared(p, a, x, z) == ordered(p, a, x, z)/normalizer
            count += 1
        if a == 0:
            assert sheared(p, a, 3, Q(2, 9), boundary=False) != ordered(p, a, 3, Q(2, 9))/normalizer
    print(count, "exact determinant comparisons and four boundary controls passed")


if __name__ == "__main__":
    exact()
