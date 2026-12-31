"""Exact tests of the exterior and endpoint bridge in exterior-reduction.md."""
from fractions import Fraction as Q
from math import factorial

from check_exterior import (add, base, combine, convert, corrections, divide, dx,
                            pair, product as wedge_product, wave)
from check_pulled import act, coordinate, multiply, product, substitute


def turned(tau, n):
    """Build the transformed bivectors from (7), then use convolution powers."""
    phi, jac, inv, _, _ = coordinate(tau, n)
    f, q, _ = wave(tau, n)
    g = substitute(f, phi)
    y = multiply(jac, substitute(q, phi))
    forms = [{}]
    for j in range(1, n+1):
        flux = combine(*((1, pair(y[i], dx(g[j-i]))) for i in range(j+1)))
        rhs = combine((1, flux), (-inv[j], base(j)),
                      *((-inv[r], act(r, forms[j-r])) for r in range(1, j)))
        forms.append(divide(rhs))
    powers = [{(): Q(1)}] + [{} for _ in range(n)]
    total = powers.copy()
    for k in range(1, n+1):
        powers = [combine(*((1, wedge_product(forms[r], powers[j-r]))
                            for r in range(1, j+1))) for j in range(n+1)]
        for j, layer in enumerate(powers):
            assert all(len(w) == 2*k and sum(w) <= 2*j for w in layer)
            total[j] = combine((1, total[j]), (Q(1, factorial(k)), layer))
    ops = [convert(v) for v in total]
    for j, op in enumerate(ops):
        assert all(2*p+k <= 2*j and (k > 0 or j == 0) for p, k in op)
    return phi, ops


def transfer(phi, op, m, *, freeze=False):
    """Direct Taylor row with repeated left differentiation of polynomials."""
    out = {}
    delta = [Q(0)] + phi[1:]
    power = [Q(1)] + [Q(0)]*(len(phi)-1)
    for l in range(m+1):
        nxt = {}
        for (p, k), c in op.items():
            add(out, (p+m+l, k), c*power[m]/factorial(l))
            add(nxt, (p, k+1), c)
            if p and not freeze:
                add(nxt, (p-1, k), p*c)
        op, power = nxt, product(power, delta)
    return out


def restore(phi, ops, **options):
    rows = []
    for n, op in enumerate(ops):
        rows.append(combine((1, op), *((-1, transfer(phi, row, n-i, **options))
                                      for i, row in enumerate(rows))))
    return rows


def reversion(phi):
    """Solve chi*phi(X chi)=1, without using any operator derivative."""
    coeff = [Q(1)]+[Q(0)]*(len(phi)-1)
    for j in range(1, len(phi)):
        power = coeff
        for i in range(1, j+1):
            power = product(power, coeff)
            coeff[j] -= phi[i]*power[j-i]
    return coeff


def direct(phi, ops):
    """Independent expansion by powers of chi and chi-1 at the inverse cut."""
    chi = reversion(phi)
    delta = [Q(0)] + chi[1:]
    powers = [[Q(1)]+[Q(0)]*(len(phi)-1)]
    for _ in range(len(phi)):
        powers.append(product(powers[-1], chi))
    rows = [{} for _ in phi]
    for i, op in enumerate(ops):
        for (p, k), c in op.items():
            factor = powers[p]
            for a in range(len(phi)-i):
                for m in range(a, len(phi)-i):
                    add(rows[i+m], (p+m+a, k+a), c*factor[m]/factorial(a))
                factor = product(factor, delta)
    return rows


def check(n=5):
    count = 0
    for tau in map(Q, [0, Q(1, 4), Q(1, 2), Q(3, 4), 1, -1, 2]):
        phi, ops = turned(tau, n)
        rows = restore(phi, ops)
        assert direct(phi, ops) == rows
        # The older path uses the raw, much larger exterior algebra.
        m = min(n, 4)
        assert rows[1:m+1] == list(corrections(tau, m))
        c = (1-2*tau)/5
        assert phi[1] == -c
        for j, row in enumerate(rows):
            assert all(p+2*k <= 4*j and p <= j+k and (k or j == 0) for p, k in row)
            for r in range(j+1):
                anchor = ops[j-r].get((0, 2*(j-r)), 0)
                assert row.get((2*r, 2*j-r), 0) == anchor*c**r/factorial(r)
                count += 1
        # A nonconstant coefficient catches an omitted product-rule branch.
        probe = [{(0, 0): Q(1)}, {}, {(1, 1): Q(1)}] + [{} for _ in range(n-2)]
        exact = direct(phi, probe)
        assert restore(phi, probe) == exact
        assert restore(phi, probe, freeze=True) != exact
    print(f"Exterior restoration through {n}: {count} boundary entries, 7 negative controls")


if __name__ == "__main__":
    check()
