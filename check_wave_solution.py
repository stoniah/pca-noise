"""Independent exact tests for the two-component elimination and normalization."""
from math import factorial
from fractions import Fraction as Q

from check_exterior import wave


# Finite bivariate polynomials keyed by (order in h, derivative index).
def plus(*terms):
    out = {}
    for c, a in terms:
        for key, value in a.items():
            out[key] = out.get(key, 0) + c*value
    return {i: x for i, x in out.items() if x}


def mon(a, h=0, z=0):
    return {(n+h, i+z): x for (n, i), x in a.items()}


def dz(a):
    return {(n, i-1): i*x for (n, i), x in a.items() if i}


def m(a):
    return plus((1, mon(a, z=2)), (-1, dz(a)))


def scalar(t, a):
    # Work in the nonsymmetric ordering written in wave-symbol.md §4.
    return plus((-1, dz(a)), (1, mon(m(m(a)), 1)), (-2*t, mon(m(mon(a, z=2)), 1)),
                (-2*t, mon(a, 1, 1)), (-t*t, mon(m(m(mon(a, z=2))), 2)),
                (-2*t*t, mon(m(mon(a, z=1)), 2)), (-t*t/4, mon(a, 2)))


def transfer(t, a):
    return plus((1, a), (-2*t, mon(a, 1, 2)), (2, mon(m(a), 1)),
                (-2*t*t, mon(m(a), 2, 2)))


def test_residuals(t):
    count = 0
    for j in range(5):
        for i in range(19):
            x = {(j, i): Q(1)}
            y = transfer(t, x)
            e = scalar(t, x)
            square = plus((1, transfer(t, y)), (-1, x), (-4*(1-t), mon(x, 1, 2)),
                          (-t*t, mon(x, 3)), (t**4, mon(x, 4, 2)))
            mult = plus((1, y), (t, mon(m(y), 1)), (-1, x),
                        (t-2, mon(m(x), 1)), (-t**3/2, mon(x, 3)))
            assert square == plus((4, mon(e, 1)), (-4*t*t, mon(e, 2, 2)))
            assert mult == plus((2*t, mon(e, 1)))
            # Omitting the quarter-term changes the square identity at every
            # nonzero tested shape, even on the constant monomial.
            bad = plus((1, e), (t*t/4, mon(x, 2)))
            wrong = plus((4, mon(bad, 1)), (-4*t*t, mon(bad, 2, 2)))
            assert (square == wrong) == (t == 0)
            # The multiplier loses all information about the scalar ODE at zero.
            if t == 0:
                assert bool(square) == bool(e) and not mult
                if i > 0:
                    assert e and square
            count += 1
    return count


def truncate(a, order):
    return {k: v for k, v in a.items() if k[0] <= order}


def times(a, b, order):
    return plus(*((x, truncate(mon(b, j, i), order)) for (j, i), x in a.items()))


def reflect(a):
    return {(j, i): (-1)**i*x for (j, i), x in a.items()}


def test_normalized(t, order):
    # The reference code expands the rational spatial multiplier geometrically.
    # Here determine the second component by the first-order operator alone.
    p, q, gamma = wave(t, order)
    x, y = ({(j, i): v for j, row in enumerate(rows) for i, v in row.items()}
            for rows in (p, q))
    scaled = truncate(transfer(t, x), order)
    g = {(j, 0): v for j, v in enumerate(gamma) if v}
    assert g == {k: v for k, v in scaled.items() if k[1] == 0}
    assert scaled == times(g, y, order)
    assert not truncate(scalar(t, x), order)
    for j in range(order+1):
        top = ((1-2*t)/5)**j/factorial(j)
        for row in (p[j], q[j]):
            assert max(row, default=0) <= 5*j
            assert row.get(5*j, 0) == top

    def pairing(a, b):
        return plus((1, times(a, reflect(b), order)), (1, times(b, reflect(a), order)))

    assert pairing(x, y) == {(0, 0): 2}
    assert pairing(x, scaled) == plus((2, g))
    # Multiplication by 1+h preserves both differential equations with fixed
    # gamma but changes the mixed invariant. Inverse scaling of the second
    # symbol and simultaneous scaling of gamma by (1+h)^2 preserves it.
    u = {(0, 0): Q(1), (1, 0): Q(1)}
    inv = {(j, 0): Q((-1)**j) for j in range(order+1)}
    p1, q1 = times(u, x, order), times(u, y, order)
    assert truncate(transfer(t, p1), order) == times(g, q1, order)
    assert not truncate(scalar(t, p1), order)
    assert pairing(p1, q1)[1, 0] == 4
    q2 = times(inv, y, order)
    g2 = times(times(g, u, order), u, order)
    assert truncate(transfer(t, p1), order) == times(g2, q2, order)
    assert pairing(p1, q2) == {(0, 0): 2}
    assert p1[1, 0] == 1 and q2[1, 0] == -1


def test(order=8):
    shapes = (Q(-1), Q(0), Q(1, 4), Q(1, 2), Q(3, 4), Q(1), Q(2))
    count = sum(test_residuals(t) for t in shapes)
    for t in shapes:
        test_normalized(t, order)
    print(f"Wave elimination: {count} monomials, {len(shapes)} exact shapes "
          f"through order {order}, two normalization controls per shape")


if __name__ == "__main__":
    test()
