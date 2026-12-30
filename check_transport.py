"""Compare formal density transport with Taylor pullback and skew division.

All coefficients are rational. No floating point eigensolver or tolerance.
"""
from check_pulled import (Q, act, base, combine, compatible, coordinate, diff,
                          divide, dx, inverse, move, multiply, pair, product,
                          substitute, wave)


def generate(r, symbol):
    return combine(*((a, move(r, i)) for i, a in symbol.items()))


def transport(rows, speed, operator, undisturbed=False):
    """Evolve each input separately, including the non-polynomial base."""
    out = [{} for _ in rows]
    for j, row in enumerate(rows):
        fixed = [row]
        for n in range(1, len(rows)-j):
            rhs = [(speed[i], operator(i+2, fixed[n-1-i])) for i in range(n)]
            if undisturbed and j == 0:
                rhs.append((speed[n-1], base(n+1)))
            fixed.append(combine(*((c/n, a) for c, a in rhs)))
        for k, term in enumerate(fixed):
            out[j+k] = combine((1, out[j+k]), (1, term))
    return out


def flux(q, f, n):
    return combine(*((1, pair(q[r], dx(f[n-r]))) for r in range(n+1)))


def check(phi, q, f, normalized=False):
    jac = [(r+1)*a for r, a in enumerate(phi)]
    u = inverse(jac)
    speed = product(diff(phi), u)
    assert product(speed, jac) == diff(phi)
    for n in range(len(phi)-1):
        assert (n+1)*u[n+1] == sum((n-2*i-2)*speed[i]*u[n-i] for i in range(n+1))

    # Chain rule compared with the literal Taylor substitution.
    g = substitute(f, phi)
    pf = multiply(jac, g)
    pq = multiply(jac, substitute(q, phi))
    assert transport(f, speed, generate) == pf
    assert transport(q, speed, generate) == pq
    assert transport([dx(a) for a in f], speed, generate) == [dx(a) for a in g]

    raw = [{}] + [divide(flux(q, f, i)) for i in range(1, len(phi))]
    pulled = transport(raw, speed, act, undisturbed=True)
    by_division = [{}]
    for j in range(1, len(phi)):
        rhs = combine((1, flux(pq, g, j)), (-u[j], base(j)),
                      *((-u[r], act(r, by_division[j-r])) for r in range(1, j)))
        assert compatible(rhs)
        by_division.append(divide(rhs))
        assert pulled[j] == by_division[j]
        if normalized:
            assert {k: a for (i, k), a in pulled[j].items() if not i} == pf[j]
            assert all(i+k <= 2*j for i, k in pulled[j])
    return pulled


def test(order=6):
    for t in (Q(0), Q(1, 101), Q(1, 2), Q(100, 101), Q(1)):
        f, q, _ = wave(t, order)
        check(coordinate(t, order)[0], q, f, normalized=True)

    # p=(1+h)/(1-h z^3), b=(1+h z^3)/(1+h) have the mixed identity
    # without the individual normalizations or the transformed degree bound.
    f = [{0: Q(1)}] + [{3*j: Q(1), 3*j-3: Q(1)} for j in range(1, order+1)]
    q = [{0: Q(1)}] + [{0: Q((-1)**j), 3: Q((-1)**(j-1))} for j in range(1, order+1)]
    for a in (Q(0), Q(1, 3), Q(-2)):
        phi = [Q(1), a] + [Q((-1)**j, j+1) for j in range(2, order+1)]
        pulled = check(phi, q, f)
        # Omitting the Jacobian denominator in the speed fails at order two
        # whenever the first coordinate correction is nonzero.
        assert (transport(f, diff(phi), generate)[2] ==
                multiply([(j+1)*c for j, c in enumerate(phi)], substitute(f, phi))[2]) == (a == 0)
        assert any(i+k > 2 for i, k in pulled[1])
    print(f"Density flow and Taylor tests passed at 5 shapes and 3 controls through order {order}")


if __name__ == "__main__":
    test()
