"""Rational controls for the formal top skew equation in exterior-spectral.md."""
from fractions import Fraction as Q

from check_contour import kernels, power
from check_pulled import (act, base, combine, compatible, coordinate, divide,
                          dx, inverse, multiply, pair, product, substitute, wave)


def top(f):
    return [v.get(2*n, Q(0)) for n, v in enumerate(f)]


def skew(tau, m):
    # Taylor-substitute the original wave, with all lower degrees kept.
    phi, jac, inv, _, _ = coordinate(tau, m)
    f, q, _ = wave(tau, m)
    g = substitute(f, phi)
    a = multiply(jac, g)
    b = multiply(jac, substitute(q, phi))
    den = [Q(1)] + [tau*x for x in phi[:-1]]
    num = [Q(1)] + [(2-tau)*x for x in phi[:-1]]
    root = product(den, top(g))
    assert root[0] == 1 and product(root, root) == jac
    assert product(den, top(a)) == product(jac, root)
    assert product(den, top(b)) == product(num, top(a))
    # Solve the skew equation independently of the two-node identity.
    forms = [{}]
    for n in range(1, m+1):
        flow = combine(*((1, pair(b[i], dx(g[n-i]))) for i in range(n+1)))
        rhs = combine((1, flow), (-inv[n], base(n)),
                      *((-inv[r], act(r, forms[n-r])) for r in range(1, n)))
        assert compatible(rhs)
        if tau == 1 and n == 3:
            # Premature deletion of degree one at n=2 breaks division at n=3.
            low = {(i, j): v for (i, j), v in forms[2].items() if i+j < 4}
            assert low == {(0, 1): -Q(311, 700)}
            broken = combine((1, rhs), (inv[1], act(1, low)))
            assert not compatible(broken)
            defect1 = sum(c*((-1)**j-(-1)**i)
                          for (i, j), c in broken.items() if i+j == 1)
            assert defect1 == Q(311, 875)
        row = divide(rhs)
        assert all(i+j <= 2*n for i, j in row)
        forms.append(row)
    # Truncate only AFTER the full recursion. Earlier truncation can spoil
    # compatibility of the lower part of a later numerator.
    forms = [{(i, j): v for (i, j), v in row.items() if i+j == 2*n}
             for n, row in enumerate(forms)]
    # Second path, opposite sign for the spatial differentiation term.
    other, _ = kernels(tau, m)
    for n in range(1, m+1):
        assert forms[n] == {(i, j): v for (i, j), v in other[n].items() if i < j and i+j == 2*n}
    # Compute the odd coordinate from a square root instead of rho*B/C.
    ratio = power(product(phi, inverse([Q(1)] + phi[:-1])), Q(1, 2))
    assert ratio[1] == (tau-3)/5
    return top(a), ratio, forms


def add(a, b):
    return [x+y for x, y in zip(a, b)]


def subtract(a, b):
    return [x-y for x, y in zip(a, b)]


def evaluate(a, x, odd):
    return [c*x**(2*i+odd) for i, c in enumerate(a)]


def defect(a, t, forms, x, y):
    tx, ty = evaluate(t, x, 1), evaluate(t, y, 1)
    left = [y-x] + [(x+y)*sum(c*(x**i*y**j-x**j*y**i)
                             for (i, j), c in row.items()) for row in forms[1:]]
    right = product(evaluate(a, x, 0), evaluate(a, y, 0))
    return subtract(product(left, add(tx, ty)),
                    [(x+y)*v for v in product(right, subtract(ty, tx))])


def run(m=6):
    assert m >= 2
    probes = controls = 0
    shapes = [Q(0), Q(1, 101), Q(1, 2), Q(100, 101), Q(1), Q(-1), Q(3)]
    for tau in shapes:
        a, t, forms = skew(tau, m)
        # At order n the cleared relation has homogeneous degree 2n+2.
        for x in range(-m-1, m+2):
            assert not any(defect(a, t, forms, Q(x), Q(1)))
            probes += 1
        for n in range(2, m+1):
            # Preserve the border and skewness. Degenerate pairs do not
            # detect this perturbation, but a generic pair must detect it.
            fake = forms.copy()
            fake[n] = combine((1, forms[n]), (1, {(1, 2*n-1): Q(1)}))
            for x in map(Q, (-1, 0, 1)):
                assert not any(defect(a, t, fake, x, Q(1)))
            err = defect(a, t, fake, Q(2), Q(1))
            assert not any(err[:n]) and err[n] == 9*(2-2**(2*n-1))
            controls += 1
    print(f"Spectral kernel through {m}: {len(shapes)*m} rows, {probes} node pairs,"
          f" {controls} border-preserving perturbations")


if __name__ == "__main__":
    run()
