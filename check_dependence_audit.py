"""Exact controls for dependence-audit.md. Fraction arithmetic only."""
from fractions import Fraction as Q
from math import comb


def differentiate(polynomial):
    return [k * c for k, c in enumerate(polynomial) if k]


def value(polynomial, x):
    return sum(c * x**k for k, c in enumerate(polynomial))


def integral(polynomial, l, r):
    return sum(c * (r**k - l**k) / k for k, c in enumerate(polynomial, 1))


def occupation(poly, eps, c, t, lo, hi, speed):
    # U has polynomial weight poly (density included).
    # Invert the two affine pieces of X = U + eps * abs(U - c).
    # Compute E[weight * 1{lo < X+t < hi}], with or without X'.
    total = Q(0)
    for left, right, slope in ((Q(0), c, 1-eps), (c, Q(1), 1+eps)):
        l = max(left, c + (lo - t - c) / slope)
        r = min(right, c + (hi - t - c) / slope)
        if l < r:
            total += integral(poly, l, r) * (slope if speed else 1)
    return total


def endpoint_derivative(poly, eps, c, t, lo, hi):
    # Differentiate the speed-weighted occupation by its moving endpoints.
    # Their speeds cancel the weight. The one-sided values at c coincide.
    def flux(x):
        slope = 1-eps if x < c else 1+eps
        u = c + (x-c) / slope
        return value(poly, u) if 0 < u < 1 else Q(0)

    return flux(lo-t) - flux(hi-t)


def cusp():
    # Beta(5,5) weight times each of four monomials, and one more IBP.
    checks = failed_without_speed = 0
    for degree in (0, 1, 2, 4):
        w = [Q(0)] * (4+degree) + [Q(630*(-1)**k*comb(4, k)) for k in range(5)]
        if degree == 0:
            assert integral(w, Q(0), Q(1)) == 1
        for poly in (w, differentiate(w)):
            dp = differentiate(poly)
            assert value(poly, Q(0)) == value(poly, Q(1)) == 0
            for eps in (Q(1, 5), Q(1, 1000), -Q(1, 13)):
                for c in (Q(1, 3), Q(3, 5)):
                    for t in (Q(0), Q(1, 10), -Q(1, 7), Q(1, 10**8)):
                        for lo, hi in ((c, c+Q(1, 10**9)), (c-Q(1, 10), c),
                                       (Q(1, 8), Q(7, 8)), (-Q(1), c), (c, Q(2))):
                            bprime = endpoint_derivative(poly, eps, c, t, lo, hi)
                            assert bprime == -occupation(dp, eps, c, t, lo, hi, False)
                            checks += 1
                            # Independent check via polynomial differentiation of
                            # integrals, approaching a cusp from either direction.
                            if t == 0 and lo == c and hi == 2:
                                for sign in (-1, 1):
                                    step = Q(sign, 10**6)
                                    d = len(poly)
                                    # Degree <= d, evaluate derivative at 0 via
                                    # one-sided Lagrange weights including node 0.
                                    for speed in (False, True):
                                        base = occupation(poly, eps, c, t, lo, hi, speed)
                                        derivative = sum(
                                            Q((-1)**(j+1)*comb(d, j), j) *
                                            (occupation(poly, eps, c, j*step, lo, hi, speed)-base)
                                            for j in range(1, d+1)) / step
                                        if speed:
                                            assert derivative == bprime
                                        elif derivative != bprime:
                                            failed_without_speed += 1
    assert failed_without_speed >= 48
    print("Cusp IBP and unweighted counterchecks:", checks, failed_without_speed)


def transpose(m):
    return [list(row) for row in zip(*m)]


def matmul(m, s):
    return [[sum(a*b for a, b in zip(row, col)) for col in zip(*s)] for row in m]


def gaussian_divergence():
    # Test the divergence in ALL np entries directly. The matrices have
    # positive squared singular values 25 and d^2 (including one collision).
    checks = 0
    for d in (2, 5):
        z = [[Q(3), Q(4)], [-Q(4*d, 5), Q(3*d, 5)]]
        tall = z + [[Q(0), Q(0)]]
        for g in (z, tall, transpose(tall)):
            n, p = len(g), len(g[0])
            x, y = Q(25, n), Q(d*d, n)
            for r in range(5):
                # Field B(G) = G (G^T G/n)^r / 2. Perturb before forming
                # the Gram matrix. Degree at most 2r+1 in each entry.
                def field(row, col, t):
                    u = [a.copy() for a in g]
                    u[row][col] += t
                    gram = matmul(transpose(u), u)
                    for _ in range(r):
                        u = matmul(u, gram)
                    return u[row][col] / (2*n**r)

                total = Q(0)
                for i in range(n):
                    for j in range(p):
                        base = field(i, j, Q(0))
                        degree = 2*r+1
                        diagonal = sum(
                            Q((-1)**(a+1)*comb(degree, a), a) *
                            (field(i, j, Q(a))-base) for a in range(1, degree+1))
                        total += diagonal - g[i][j]*base

                # q(y) = y^(r+1). The gap term includes the confluent value.
                gap = sum(x**a*y**(r-a) for a in range(r+1))
                analytic = gap + sum(
                    (r+1+Q(abs(n-p)-1, 2)-n*u/2)*u**r for u in (x, y))
                assert total == analytic and gap > 0
                checks += 1
    print("Gaussian entry derivatives, including repeated roots:", checks)


def margins():
    # Positive C^2 kernel. Compute moments by polynomial integration.
    k = [Q(35, 32) * x for x in (1, 0, -3, 0, 3, 0, -1)]
    assert [integral([Q(0)]*j + k, Q(-1), Q(1)) for j in range(3)] == [1, 0, Q(1, 9)]
    for _ in range(3):
        assert value(k, Q(-1)) == value(k, Q(1)) == 0
        k = differentiate(k)

    # Bound powers of n after multiplying the signed pairings by n^(1/3).
    a, e, width = Q(1, 3), Q(1, 1000), Q(2, 9)
    terms = dict(speed=a-470*e, smoothing=a+20*e-2*width,
                 derivative=width-490*e, gradient=width-499*e,
                 square=-a+3*e+width, coupling=-a+13*e+width)
    assert max(terms.values()) <= -Q(9, 100)
    assert -a+10*e+2*width > 0  # naive derivative substitution loses the estimate
    print("Kernel moments and powers:", {k: str(v) for k, v in terms.items()})


if __name__ == "__main__":
    cusp()
    gaussian_divergence()
    margins()
