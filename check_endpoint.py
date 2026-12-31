"""Exact endpoint audit for the signed Laguerre count.

A polynomial is a sparse dict (order in t, power of s) -> rational,
with a separately specified exponential exp(-p s/2). No quadrature.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb, factorial

from check_branch import choose
from check_exterior import add, combine
from check_ordered import pfaffians
from check_pulled import coordinate, multiply, substitute, wave

ONE = {(0, 0): Q(1)}
X = {(0, 1): Q(1)}


def mul(a, b, order):
    out = {}
    for (j, i), v in a.items():
        for (k, r), c in b.items():
            if j+k <= order:
                add(out, (j+k, i+r), v*c)
    return out


def derivative(a, p):
    return combine((-Q(p, 2), a), (1, {(j, i-1): i*v for (j, i), v in a.items() if i}))


def tail(a, p):
    """Integral from s to infinity, stripping off the same exponential."""
    out = {}
    for (j, i), v in a.items():
        c = v*Q(2, p)
        for k in range(i, -1, -1):
            add(out, (j, k), c)
            c *= k*Q(2, p)
    return out


def pull(a, p, shift, order, density=False):
    """Taylor evaluation at s+shift, with a Jacobian for densities."""
    power = ONE
    out = {}
    for k in range(order+1):
        for key, c in mul(a, power, order).items():
            add(out, key, c/factorial(k))
        power = mul(power, shift, order)
        a = derivative(a, p)
    if density:
        out = mul(out, combine((1, ONE), (1, derivative(shift, 0))), order)
    return out


def upper_integrals(rows, order):
    @lru_cache(None)
    def upper(ids):
        # Expand along the last column (smallest point).
        if not ids:
            return ONE
        p = len(ids)
        return tail(combine(*(
            ((-1)**(p+i+1), mul(rows[j], upper(ids[:i]+ids[i+1:]), order))
            for i, j in enumerate(ids))), p)
    return upper


def signed_chambers(size, a):
    """Split the original monomial Vandermonde by the exact count."""
    rows = [{(0, i+a): Q(1)} for i in range(size)]
    upper = upper_integrals(rows, 0)

    @lru_cache(None)
    def lower(ids):
        # Expand along the first column and integrate over [0,s].
        if not ids:
            return [ONE]
        terms = [{} for _ in range(len(ids)+1)]
        for i, j in enumerate(ids):
            for p, r in enumerate(lower(ids[:i]+ids[i+1:]), 1):
                u = tail(mul(rows[j], r, 0), p)
                add(terms[0], (0, 0), (-1)**i*u.get((0, 0), 0))
                terms[p] = combine((1, terms[p]), ((-1)**(i+1), u))
        return terms

    full = tuple(range(size))
    mass = upper(full)[0, 0]
    assert lower(full)[0] == {(0, 0): mass}
    result = [{} for _ in range(size+1)]
    for k in range(size+1):
        for ids in combinations(full, k):
            rest = tuple(i for i in full if i not in ids)
            sign = (-1)**(sum(ids)-k*(k-1)//2)
            for r, b in enumerate(lower(rest)):
                pol = mul(upper(ids), b, 0)
                for p in range(k+1):
                    if p % 2 and k % 2 == 0:
                        continue
                    w = (-1)**((p+1)//2)*comb(k//2, p//2)
                    for key, c in pol.items():
                        add(result[p], (k+r, key), sign*w*c/mass)
    assert result[0] == {(0, (0, 0)): 1}
    assert all(r == p for p, row in enumerate(result) for r, _ in row)
    return [{key: c for (_, key), c in row.items()} for row in result]


def laguerre(size, d):
    assert d >= 1 and d % 2
    a = (d-1)//2
    rows = [{(0, a+i): Q((-1)**i*comb(j+d, j-i), factorial(i))
             for i in range(j+1)} for j in range(size)]
    norms = [Q(factorial(i+d), factorial(i)) for i in range(size)]
    c = Q((-1)**(size-1), 2**(a+1))
    for j in range(a):
        c /= Q(size+1, 2)+j
    k = [[Q(0)]*(size+1) for _ in range(size+1)]
    for i in range(1, size):
        k[i][i-1], k[i-1][i] = i/norms[i-1], -i/norms[i-1]
    k[-2][-1], k[-1][-2] = -2*c, 2*c
    f = combine((2*c, rows[-1]))
    B = 8*c*c*norms[-1]
    q = combine(((2*size+d-1)/B, f),
                ((1-d*d)/B, {(j, i-1): v for (j, i), v in f.items() if i}))
    return rows, pfaffians(k), f, q


def moment(a):
    # Integral from s to infinity of (x-s) times a(x) exp(-x).
    return tail(tail(a, 2), 2)


def flat_second(f, q, order):
    # Integrate the translated wedge in the larger variable first.
    # Given u>v>s the common translation ranges over [0,v-s].
    df = derivative(f, 1)
    inner = combine((1, mul(tail(df, 1), q, order)), (-1, mul(tail(q, 1), df, order)))
    return combine((Q(1, 4), moment(inner)))


def check(size, d, order):
    shift = {(1, 2): Q(1), (2, 3): Q(2)}
    # Lagrange inversion of x(1+tx+2t²x²).
    undo = {}
    for j in range(1, order+1):
        v = sum((-1)**k*comb(j+k, k)*comb(k, j-k)*2**(j-k) for k in range(j+1))
        add(undo, (j, j+1), Q(v, j+1))
    assert pull(combine((1, X), (1, shift)), 0, undo, order) == X
    original = signed_chambers(size, (d-1)//2)
    rows, pf, f, q = laguerre(size, d)
    assert flat_second(f, q, order) == original[2]

    def at_cut(jacobian):
        upper = upper_integrals([pull(r, 1, shift, order, jacobian) for r in rows], order)
        out = []
        for p in range(size+1):
            terms = []
            for ids in combinations(range(size), p):
                minor = pf(ids+(size,) if p % 2 else ids)
                if minor:
                    terms.append((Q(minor, 2**p), upper(ids)))
            out.append(combine(*terms))
        return out

    exact = at_cut(True)
    missing = at_cut(False)
    for p, u in enumerate(exact):
        assert u == pull(original[p], p, shift, order)
        assert pull(u, p, undo, order) == original[p]
        if p:
            assert u != missing[p]
            assert pull(u, p, shift, order) != original[p]
        if p % 2:
            assert u  # Reversing the scalar column changes every odd coefficient.

    F = pull(f, 1, shift, order, True)
    Q2 = pull(q, 1, shift, order, True)
    defect = combine((1, flat_second(F, Q2, order)), (-1, exact[2]))
    assert defect
    jac = combine((1, ONE), (1, derivative(shift, 0)))
    rho = pull(mul(f, q, order), 2, shift, order, True)
    # Twice the discrepancy is the excess of the old first moment
    # at the moved cut over the moment of the two new profiles.
    twice = combine((1, pull(moment(mul(f, q, order)), 2, shift, order)),
                    (-1, moment(mul(F, Q2, order))))
    assert twice == combine((2, defect))
    assert derivative(derivative(twice, 2), 2) == combine(
        (-1, mul(derivative(jac, 0), tail(rho, 2), order)))
    # The quadratic displacement has coefficient one.
    assert {(0, i): c for (j, i), c in defect.items() if j == 1} == combine(
        (-1, tail(moment(mul(f, q, order)), 2)))


def check_density(size, d):
    """Clear the exponential, the real power and the last Laguerre norm."""
    def lag(j):
        return {(0, i): (-1)**i*choose(j+d, j-i)/factorial(i) for i in range(j+1)}

    def prod(a, b):
        return mul(a, b, 0)

    def diff(a):
        return derivative(a, 0)

    z = lag(size-1)
    z2 = prod(z, z)
    wr = combine((1, prod(diff(z), diff(z))), (-1, prod(z, diff(diff(z)))))
    r = combine((1, prod(X, prod(X, wr))), ((d+1)/2, z2))
    ell = 2*size+d-1
    # T(fq) = exp(-X) X^(d-1) r / h_(N-1).
    assert combine((1, prod(X, diff(r))), (d-1, r), (-1, prod(X, r))) == combine(
        ((d*d-1)/2, z2), (-ell/2, prod(X, z2)))
    direct = {}
    ratio = Q(1)
    for i in reversed(range(size)):
        direct = combine((1, direct), (ratio, prod(lag(i), lag(i))))
        if i:
            ratio *= (i+d)/i
    assert direct == combine((1, prod(X, wr)), (1, z2), (-1, prod(z, diff(z))))


def check_flat_symbol(tau):
    # At the first nonlinear order, use the actual coordinate and actual
    # profiles, then deliberately recompute the translation integral.
    phi, jac = coordinate(tau, 3)[:2]
    f, q, _ = wave(tau, 3)
    F = multiply(jac, substitute(f, phi))
    G = multiply(jac, substitute(q, phi))
    j = 2 if tau == Q(1, 2) else 1
    assert phi[j] == (Q(1, 28) if j == 2 else (2*tau-1)/5)
    for k in range(1, j+1):
        diagonal = {}
        for r in range(k+1):
            for i, a in G[r].items():
                for l, b in F[k-r].items():
                    add(diagonal, i+l+1, -a*b*((-1)**l+(-1)**i))
        expected = {} if k < j else {2*j+1: 4*j*(j+1)*phi[j]}
        assert diagonal == expected


def run(order=3, largest=5):
    for tau in map(Q, (0, "1/100", "1/3", "1/2", "3/4", 1, 2)):
        check_flat_symbol(tau)
    print("Nonlinear translation defect checked on seven Airy symbols")
    for n in range(1, 16):
        for d in map(Q, ("-99/100", "-1/3", 0, 1, "7/3", 200)):
            check_density(n, d)
    print("90 exact Laguerre tail derivatives and sums of squares checked")
    for n in range(2, largest+1):
        for d in (1, 3):
            check(n, d, order)
    print(f"Ordered endpoint through order {order}: sizes 2..{largest}, d=1,3, both parities,"
          " inverse, Jacobian controls and second-coefficient defect checked")


if __name__ == "__main__":
    run()
