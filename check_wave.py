"""Exact parity, skew inverse and gap checks for edge-wave.md."""
from fractions import Fraction as Q
from math import factorial
from itertools import product

from check_global import det, laguerre, moments, primitive, multiply, tails


def transpose(a):
    return list(map(list, zip(*a, strict=True)))


def matmul(a, b):
    return [[multiply(u, v) for v in transpose(b)] for u in a]


def outer(x, y):
    return [[u*v for v in y] for u in x]


def total(a, b):
    return [[x+y for x, y in zip(u, v, strict=True)] for u, v in zip(a, b, strict=True)]


def scale(a, k):
    return [[k*x for x in row] for row in a]


def eye(n):
    return [[Q(i == j) for j in range(n)] for i in range(n)]


def border(a, x):
    return [row+[v] for row, v in zip(a, x, strict=True)] + [[-v for v in x]+[Q(0)]]


def skew(p, alpha):
    # 1/h_0 at alpha = -1 is immaterial.
    def term(i, j):
        if i <= j:
            return -term(j, i) if i < j else Q(0)
        return Q(factorial(i), 2*factorial(i+alpha))
    return [[term(i, j) for j in range(p)] for i in range(p)]


def shifted(poly, k, size):
    assert len(poly)+k <= size or not any(poly[size-k:])
    return ([Q(0)]*k+poly+[Q(0)]*size)[:size]


def derivative(p, alpha):
    # Test A b = -diag(1/h_i) b' + kappa e F, multiplying by x/w.
    size = p+1
    polys = [[Q(1)]+[Q(0)]*p if i == 0 else laguerre(i, alpha, 0, size)
             for i in range(p)]
    h_inv = [Q(factorial(i), factorial(i+alpha)) if i+alpha >= 0 else Q(0)
             for i in range(p)]
    ab = matmul(skew(p, alpha), polys)
    f = laguerre(p, alpha-1, 0, size)
    kappa = p*h_inv[-1]/2
    for i, poly in enumerate(polys):
        dx = [(j+Q(alpha, 2))*c-d/2 for j, (c, d) in enumerate(zip(poly, shifted(poly, 1, size)))]
        assert shifted(ab[i], 1, size) == [-h_inv[i]*d+kappa*u for d, u in zip(dx, f)]
    y = laguerre(p-1, alpha+1, 0, size)
    assert [sum(col) for col in transpose(polys)] == y
    for j in range(size):
        prev = y[j-1] if j else Q(0)
        lhs = p*(p+alpha)*f[j]
        rhs = alpha*((j+Q(alpha, 2))*y[j]-prev/2)
        rhs -= ((2*p+alpha)*prev-alpha*(alpha+2)*y[j])/2
        assert lhs == rhs


def direct(p, a, x, z, weights=None):
    # Square count combinations using ordered monomials.
    # Work in the monomial basis independently of the Laguerre matrix A.
    d = p+a
    full = moments(d, 0, 1)
    m = moments(d, x, z)
    w = moments(2*d, x, z*z, Q(1))
    w0 = moments(2*d, 0, 1, Q(1))

    def pair(i, j, b):
        return multiply(tails(j), b[i:i+j+1])-multiply(tails(i), b[j:j+i+1])

    # The moment matrix here uses sign with lower coordinate in the row.
    pair0 = [[pair(i, j, w0) for j in range(a, d)] for i in range(a, d)]
    pair1 = [[pair(i, j, w) for j in range(a, d)] for i in range(a, d)]
    full, m = full[a:], m[a:]
    cross = total(outer(full, m), scale(outer(m, full), -1))

    def square(u, v):
        matrix = total(total(pair0, scale(pair1, -u)), scale(cross, -v))
        if p % 2:
            matrix = border(matrix, [f-v*t for f, t in zip(full, m)])
        return det(matrix)
    normalizer = square(0, 0)
    p0 = square(1, 1)
    if weights is not None:
        # Recover *all* signed mass coefficients relative to the constant,
        # independently of the reduction to even and odd counts.
        values = [square(1-j*j, 1-j)/p0 for j in range(2*p+1)]
        polynomial = [Q(0)]*(2*p+1)
        basis = [Q(1)]
        for i in range(2*p+1):
            for j, b in enumerate(basis):
                polynomial[j] += values[0]*b
            values = [y-x for x, y in zip(values, values[1:])]
            basis = [(u-i*v)/(i+1) for u, v in zip([Q(0)]+basis, basis+[Q(0)])]
        mass = [Q(1)]
        for i in range(1, p+1):
            mass.append((polynomial[i]-sum(mass[j]*mass[i-j] for j in range(1, i)))/2)
        for j in range(2*p+1):
            assert polynomial[j] == sum(mass[i]*mass[j-i] for i in range(p+1) if 0 <= j-i <= p)
        assert sum(mass)**2*p0 == normalizer
        # Check the ordinary generating function and the shifted odd term.
        for z0, u in ((Q(0), Q(1)), (Q(3, 5), Q(4, 5)), (Q(12, 13), Q(5, 13))):
            def aux(t):
                return sum(m*(1-t*t)**(j//2)*(1-t)**(j%2) for j, m in enumerate(mass))
            plus, minus = aux(u), aux(-u)
            direct_sum = sum(m*z0**j for j, m in enumerate(mass))
            assert direct_sum == (plus+minus)/2+(z0-1)*(minus-plus)/(2*u)
        return tuple((sum(m*(1-u*u)**(j//2)*(1-u)**(j%2)
                          for j, m in enumerate(mass))/sum(mass))**2 for u in weights)
    # Derivative in formal count weight at zero is obtained by a symmetric
    # difference in v since u has zero derivative and the determinant is quadratic.
    diff = (square(1, 0)-square(1, 2))/2
    assert p0 > 0
    return p0/normalizer, (p0+diff)**2/(p0*normalizer)


def reduced(p, a, x, z, weights=(1, -1)):
    d = p+a
    psi = [laguerre(i, 2*a, a, d) for i in range(p)]
    t = [primitive(v) for v in psi]
    m = matmul(psi, [[u] for u in moments(d, x, z)])
    m = [u[0] for u in m]
    w = moments(2*d, x, z*z, Q(1))
    gram = [w[i:i+d] for i in range(d)]
    h = matmul(matmul(t, gram), transpose(psi))
    A = skew(p, 2*a)
    c = [(-1)**(p-1)*Q(1, 2**(1+a))/product_gamma(p, a)]*p
    am = [multiply(row, m) for row in A]
    ch = matmul([c], h)[0]
    out = []
    for wgt in weights:
        block = total(total(eye(p), scale(matmul(A, h), -wgt**2)), scale(outer(c, m), -wgt))
        matrix = [row+[-wgt**2*val] for row, val in zip(block, am)]
        matrix.append([v/2-wgt*u for u, v in zip(ch, m)]+[1-wgt*multiply(c, m)])
        out.append(det(matrix))
    return tuple(out)


def product_gamma(p, a):
    result = Q(1)
    for k in range(a):
        result *= Q(p+1, 2)+k
    return result


def exact():
    for p, alpha in product(range(2, 14), range(-1, 10)):
        derivative(p, alpha)
    print("132 polynomial differential identities passed")
    count = 0
    for p, a in product(range(2, 10), range(4)):
        for x, z in ((1, Q(3, 5)), (3, Q(2, 9)), (8, Q(1, 50))):
            assert direct(p, a, x, z) == reduced(p, a, x, z)
            count += 2
    print(count, "exact determinant comparisons passed across both parities and signs")
    weights = (Q(-1), Q(-2, 3), Q(0), Q(1, 4), Q(1))
    count = 0
    for p, a in product(range(2, 10), range(4)):
        args = p, a, 3, Q(2, 9), weights
        assert direct(*args) == reduced(*args)
        count += len(weights)
    print(count, "exact count comparisons from full polynomial recovery passed")


if __name__ == "__main__":
    exact()
