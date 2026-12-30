"""Exact coefficient checks for the coordinate change in edge-exterior.md §5."""

from fractions import Fraction as Q
from math import factorial

from check_exterior import add, base, combine, divide, dx, move, pair, times_x, wave, wedge


def product(a, b):
    """Truncated product in X = h x with equal working precisions."""
    assert len(a) == len(b)
    return [sum(a[k]*b[j-k] for k in range(j+1)) for j in range(len(a))]


def inverse(a):
    assert a[0] == 1
    v = [Q(1)]
    for j in range(1, len(a)):
        v.append(-sum(v[k]*a[j-k] for k in range(j)))
    return v


def diff(a):
    return [i*a[i] for i in range(1, len(a))] + [Q(0)]


def coordinate(tau, order):
    def defect(p):
        jac = [(i+1)*v for i, v in enumerate(p)]
        numerator = product(product(jac, jac), product(p, [Q(1)] + p[:-1]))
        den = [Q(1)] + [tau*v for v in p[:-1]]
        return jac, den, [x-y for x, y in zip(numerator, product(den, den))]

    phi = [Q(1)]
    for j in range(1, order+1):
        phi.append(-defect(phi + [Q(0)])[2][j]/(2*j+3))
    jac, den, err = defect(phi)
    assert not any(err)
    root = [Q(1)]
    for j in range(1, order+1):
        root.append((jac[j]-sum(root[k]*root[j-k] for k in range(1, j)))/2)
    assert product(root, root) == jac
    inv = inverse(jac)
    a = product(jac, inverse(den))
    b = product(diff(jac), inv)
    potential = [-tau**2*u/4 - v/2 + 3*w/4 for u, v, w in zip(
        product(a, a), product(diff(diff(jac)), inv), product(b, b))]
    return phi, jac, inv, product(den, inverse(root)), potential[:-2]


def substitute(data, phi):
    """Taylor expansion at x of the original series evaluated at x phi(hx)."""
    delta = [Q(0)] + phi[1:]
    power = [Q(1)] + [Q(0)]*(len(phi)-1)
    result = [{} for _ in phi]
    for k in range(len(phi)):
        for r in range(k, len(phi)):
            if not power[r]:
                continue
            for m in range(len(phi)-r):
                shifted = {i+k: a for i, a in data[m].items()}
                row = times_x(shifted, r+k)
                result[m+r] = combine((1, result[m+r]), (power[r]/factorial(k), row))
        power = product(power, delta)
    return result


def multiply(s, f):
    return [combine(*((s[r], times_x(f[j-r], r)) for r in range(j+1)))
            for j in range(len(f))]


def act(r, form):
    out = {}
    for (i, j), c in form.items():
        for k, a in move(r, i).items():
            wedge(out, (k, j), c*a)
        for k, a in move(r, j).items():
            wedge(out, (i, k), c*a)
    return out


def compatible(rhs):
    # Evaluate at v=-z before performing any division.
    defect = {}
    for (i, j), c in rhs.items():
        add(defect, i+j, c*((-1)**j - (-1)**i))
    return not defect


def check(tau, order):
    phi, jac, inv, mult, potential = coordinate(tau, order)
    f, q, _ = wave(tau, order)
    g = substitute(f, phi)
    pulled_f = multiply(jac, g)
    pulled_q = multiply(jac, substitute(q, phi))
    assert multiply(inv, pulled_f) == g
    y = multiply(mult, g)
    forms = [None]
    for j in range(order+1):
        assert max(y[j], default=0) <= max(2*j-3, 0)
        source = combine(*((potential[r], times_x(y[j-2-r], r)) for r in range(j-1)))
        assert source == {i-1: i*c for i, c in y[j].items() if i}
        if j >= 2:
            assert (2*j-3)*y[j].get(2*j-3, 0) == potential[j-2]
        assert all(max(a[j], default=0) <= 2*j for a in (pulled_f, g, pulled_q))
        assert pulled_q[j].get(0, 0) == (j == 0)
        if not j:
            continue
        flux = combine(*((1, pair(pulled_q[i], dx(g[j-i]))) for i in range(j+1)))
        if j == 1:
            assert compatible(flux) == (tau == Q(1, 2))
        rhs = combine((1, flux), (-inv[j], base(j)),
                      *((-inv[r], act(r, forms[j-r])) for r in range(1, j)))
        assert compatible(rhs)
        form = divide(rhs)
        assert all(i+k <= 2*j for i, k in form)
        assert {k: a for (i, k), a in form.items() if not i} == pulled_f[j]
        forms.append(form)


if __name__ == "__main__":
    for t in range(9):
        check(Q(t, 8), 7)
    print("Pulled profiles, divisibility, borders and weights passed at 9 nodes through order 7")
