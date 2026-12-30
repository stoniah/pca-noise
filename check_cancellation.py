"""Exact finite checks of the cancellation theorem in contour-cancellation.md.

A monomial is a sorted tuple of positive exponents, *not* Lean variable indices.
Test actual node lists by their scalar powers. No interpolation or polynomial
evaluation library is used.
"""
from itertools import product
from math import prod


def value(poly, nodes):
    return sum(c * prod(sum(x**r for x in nodes) for r in word)
               for word, c in poly.items())


def grid(poly):
    """Implement finite_iff directly, evaluating every grid entry, even on failure."""
    exponents = set().union(*poly)
    e = sum(r % 2 == 0 for r in exponents)
    degree = max(map(len, poly), default=0)
    evaluated = differences = 0
    for counts in product(range(degree+1), repeat=len(exponents)):
        nodes = [2**k for k, count in enumerate(counts) for _ in range(count)]
        base = value(poly, nodes)
        for k in range(e):
            evaluated += 1
            u = 2**k
            differences += base != value(poly, nodes+[u, -u])
    assert evaluated == e*(degree+1)**len(exponents)
    return not differences, evaluated


def obstruction(e):
    """Linear combination with powers 6,12,...,6e, invisible at e-1 radii."""
    # z times the monic polynomial with roots 64**k, k=0,...,e-2.
    coefficients = [0, 1]
    for k in range(e-1):
        a = 64**k
        coefficients = [x-a*y for x, y in zip([0]+coefficients, coefficients+[0])]
    return {(6*j,): c for j, c in enumerate(coefficients) if c}


def run():
    # Include constants, repeated factors, odd-only inputs, and mixtures.
    terms = [(), (1,), (1, 1, 1), (1, 2), (2, 2), (4,)]
    total = passed = checks = 0
    for coeffs in product((-1, 0, 1), repeat=len(terms)):
        poly = {w: c for w, c in zip(terms, coeffs) if c}
        expected = all(r % 2 for w in poly for r in w)
        actual, count = grid(poly)
        assert actual == expected
        total += 1
        passed += actual
        checks += count
    print(total, "polynomials,", passed, "cancel,", checks, "exact grid comparisons")

    for e in range(1, 13):
        poly = obstruction(e)
        assert len(poly) == e
        for nodes in ([], [0], [1, 3, 5], [2, -2, 1, 1, -7]):
            baseline = value(poly, nodes)
            for k in range(e):
                u = 2**k
                delta = value(poly, nodes+[u, -u])-baseline
                assert delta == 2*u**6*prod(u**6-64**i for i in range(e-1))
                assert (delta != 0) == (k == e-1)
        if e <= 6:
            assert not grid(poly)[0]
    # Empty base lists alone miss the P1 P2 term, even with arbitrary radii.
    mixed = {(1, 2): 1}
    assert value(mixed, [3, -3]) == value(mixed, []) == 0
    assert value(mixed, [1, 3, -3])-value(mixed, [1]) == 18

    # Over F_5 the one-radius condition need not enforce odd support.
    # (P2^5-P2) vanishes on all F_5 inputs although the formal polynomial is nonzero.
    for n in range(5):
        for nodes in product(range(5), repeat=n):
            assert value({(2,)*5: 1, (2,): -1}, nodes) % 5 == 0
    print("12 missing-radius obstructions, empty-base and finite-field controls passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled")
    run()
