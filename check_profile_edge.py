"""Rational tests of the sign-profile comparison in edge-profile-prior.md."""

from fractions import Fraction as Q
from itertools import product
from math import prod
from random import Random


def solve(matrix, rhs):
    a = [row + [b] for row, b in zip(matrix, rhs)]
    for j in range(len(rhs)):
        k = next(i for i in range(j, len(rhs)) if a[i][j])
        a[j], a[k] = a[k], a[j]
        a[j] = [v / a[j][j] for v in a[j]]
        for i in range(len(rhs)):
            if i != j and a[i][j]:
                a[i] = [v - a[i][j] * u for v, u in zip(a[i], a[j])]
    return [row[-1] for row in a]


def fold_series(d, q):
    """Solve the original coupled system and its null-vector equations."""
    n, p = len(d), len(d[0])
    m = n + p
    assert q**2 == Q(p, n)
    assert not any(map(sum, zip(*d)))
    zero = [Q(0)] * (2*m + 1)
    base = [Q(1)] * n + [1/q] * p + [Q(1)] * n + [1/q**2] * p + [1+q]

    def action(x, varying):
        out = [Q(0)] * m
        for a in range(n):
            for i in range(p):
                s = d[a][i] if varying else Q(1, n)
                out[a] += s * x[n+i]
                out[n+i] += s * x[a]
        return out

    def residual(coeffs, varying=True):
        # Extract [e^k] of x*(t-Wx)-1, y*(t-Wx)-x*(Wy), sum(y_row)-n.
        k = len(coeffs) - 1
        r = zero.copy()
        for j, c in enumerate(coeffs):
            wx, wy = action(c, False), action(c[m:], False)
            if j and varying:
                a = coeffs[j-1]
                wx = list(map(sum, zip(wx, action(a, True))))
                wy = list(map(sum, zip(wy, action(a[m:], True))))
            b = coeffs[k-j]
            for i in range(m):
                r[i] += b[i] * (c[-1] - wx[i])
                r[m+i] += b[m+i] * (c[-1] - wx[i]) - b[i] * wy[i]
        if k == 0:
            r[:m] = [v-1 for v in r[:m]]
        r[-1] = sum(coeffs[k][m:m+n]) - (n if k == 0 else 0)
        return r

    assert not any(residual([base]))
    columns = []
    for i in range(len(zero)):
        unit = zero.copy()
        unit[i] = Q(1)
        columns.append(residual([base, unit], False))
    jacobian = list(map(list, zip(*columns)))
    coeffs = [base]
    for _ in range(4):
        coeffs.append(solve(jacobian, [-v for v in residual(coeffs + [zero])]))
        assert not any(residual(coeffs))
    t = [c[-1] for c in coeffs]
    return [sum(t[j]*t[k-j] for j in range(k+1)) for k in range(5)], coeffs


def prediction(d, q):
    n = len(d)
    r = list(map(sum, d))
    m2, m3, m4 = [sum(x**k for x in r)/n for k in (2, 3, 4)]
    path = sum(sum(x*y for x, y in zip(col, r))**2 for col in zip(*d))/n
    b = (1+q)**2
    c = -(9*q*q + 6*q + 9)/(4*q*q)
    return [b, 0, b*m2/q**3, b*m3/q**4, b*(m4 + 2*path + c*m2**2)/q**5]


def check_gradient(d, q, coeffs, h):
    """Compare the null-vector derivative with exact quartic interpolation."""
    n, p = len(d), len(d[0])
    m = n+p
    assert not any(map(sum, zip(*h)))

    def at(j):
        return prediction([[x+j*y for x, y in zip(v, w)] for v, w in zip(d, h)], q)

    gradient = [(a - 8*b + 8*c - f)/Q(12)
                for a, b, c, f in zip(at(-2), at(-1), at(1), at(2))]
    denom = [sum(c[m:2*m]) for c in coeffs]

    def bilinear(x, y):
        return sum(h[a][i]*(x[a]*y[n+i] + x[n+i]*y[a])
                   for a in range(n) for i in range(p))

    for k in range(1, 5):
        lhs = sum(gradient[j]*denom[k-j] for j in range(k+1))
        rhs = 2*sum(coeffs[k-i-j-1][-1]*bilinear(coeffs[i], coeffs[j][m:])
                    for i in range(k) for j in range(k-i))
        assert isinstance(lhs, Q) and isinstance(rhs, Q) and lhs == rhs


def check_folds():
    rng = Random(1905)
    count = 0
    for n, p, q in [(8, 2, Q(1, 2)), (4, 4, Q(1)), (3, 12, Q(2)),
                    (9, 4, Q(2, 3)), (4, 9, Q(3, 2))]:
        for case in range(3):
            weights = [[rng.randrange(1, 11) for _ in range(n)] for _ in range(p)]
            if case == 0:
                weights = [weights[0]] * p
            if case == 1:
                weights[0] = [1] * n
            cols = [[Q(v, sum(w)) - Q(1, n) for v in w] for w in weights]
            d = list(zip(*cols))
            poly, coeffs = fold_series(d, q)
            assert poly == prediction(d, q)
            h = [[Q((a+1)*(i+1) % 7, n) for i in range(p)] for a in range(n-1)]
            h.append([-sum(col) for col in zip(*h)])
            check_gradient(d, q, coeffs, h)
            count += 1
    return count


def check_trace():
    # Rational column amplitudes of unit length. No rotation approximation.
    cols = [[Q(x, 7) for x in c] for c in [(2, 3, 6), (6, 2, 3), (6, 3, 2)]]
    n, p = len(cols[0]), len(cols)
    d = [[x*x - Q(1, n) for x in col] for col in cols]
    total = Q(0)
    for signs in product([-1, 1], repeat=n*p):
        u = [[x*signs[i*n+a] for a, x in enumerate(col)] for i, col in enumerate(cols)]
        total += sum(sum(x*y for x, y in zip(v, w))**2 for v in u for w in u)
    full = sum(sum(row)**2 for row in zip(*d))
    diag = sum(x*x for col in d for x in col)
    assert diag > 0
    assert total / 2**(n*p) == p + Q(p*(p-1), n) + full - diag
    return 2**(n*p)


def check_sphere(n):
    def moment(*powers):
        return Q(prod(prod(range(1, 2*k, 2)) for k in powers),
                 prod(n + 2*j for j in range(sum(powers))))

    mean = n*moment(2)
    variance = n*moment(4) + n*(n-1)*moment(2, 2) - mean**2
    assert mean == Q(3, n+2)
    assert variance == Q(24*(n-1), (n+2)**2*(n+4)*(n+6))


if __name__ == "__main__":
    for dim in range(2, 102):
        check_sphere(dim)
    print(f"Profile comparison: {check_folds()} folds and gradients, {check_trace()} signs, 100 sphere moments.")
