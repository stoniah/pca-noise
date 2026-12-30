"""Exact checks for the count remainder audit. No asymptotics here."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, factorial, prod
from random import Random

from check_alternating import det, pf
from check_ordered import border


def interpolate(values):
    """Polynomial coefficients from its values at 0, ..., degree."""
    y, result, basis = values[:], [Q(0)]*len(values), [Q(1)]
    for i in range(len(values)):
        for j, b in enumerate(basis):
            result[j] += y[0]*b
        y = [b-a for a, b in zip(y, y[1:])]
        basis = [(a-i*b)/(i+1) for a, b in zip([Q(0)]+basis, basis+[Q(0)], strict=True)]
    return result


def omega(x, y):
    return sum(x[i]*y[i+1]-x[i+1]*y[i] for i in range(0, len(x), 2))


def signed(rows):
    if len(rows) % 2:
        rows = rows+[[0]*(len(rows[0])-1)+[-1]]
    return pf([[omega(x, y) for y in rows] for x in rows])


def gram_checks():
    rng = Random(319)
    tests, sharp = 0, 0
    for p in range(3, 13):
        width = 2*p+2
        vectors = [[rng.randrange(-5, 6) for _ in range(width-1)]+[0] for _ in range(p)]
        for exceptional in (0, 1):
            # Approximate all but possibly the first row in a subspace of
            # dimension d. The last coordinate pair encodes the odd border.
            d = p//2
            values = []
            for eps in range(p+1):
                rows = [[v if i < exceptional or j < d else eps*v for j, v in enumerate(x)]
                        for i, x in enumerate(vectors)]
                val = signed(rows)
                gram = [[sum(a*b for a, b in zip(x, y, strict=True)) for y in rows] for x in rows]
                assert val**2 <= det(gram)
                values.append(val)
                tests += 1
            coeff = interpolate(values)
            cutoff = p-d-exceptional
            assert not any(coeff[:cutoff])
            if exceptional and coeff[cutoff]:
                sharp += 1
    assert sharp > 0
    return tests, sharp


def row_checks():
    # A skew entry is quadratic in the row data. A term of the full
    # Pfaffian is linear in each distinct row, even across the odd border.
    rng = Random(799)
    comparisons = 0
    for p in range(1, 7):
        data = [[[rng.randrange(-2, 3) for _ in range(2*p+1)]+[0] for _ in range(3)]
                for _ in range(p)]
        coeff = [0]*(2*p+1)
        for indices in product(range(3), repeat=p):
            coeff[sum(indices)] += signed([data[i][a] for i, a in enumerate(indices)])
        for h in range(-p, p+1):
            rows = [[x+h*y+h*h*z for x, y, z in zip(*triple, strict=True)] for triple in data]
            assert signed(rows) == sum(v*h**i for i, v in enumerate(coeff))
            comparisons += 1
    return comparisons


@lru_cache(None)
def ordered(i, j):
    # Integral of x^i y^j exp(-x-y) over x > y > 0.
    return sum(Q(factorial(i)*factorial(j+l), factorial(l)*2**(j+l+1)) for l in range(i+1))


def shifted_normalizer(beta, n, a, wall):
    # Replace x^a by (x+wall)^a after rescaling the exponential to exp(-x).
    coeff = [comb(a, i)*wall**(a-i) for i in range(a+1)]
    if beta == 4:
        ids = range(2*n)
        return pf([[(j-i)*sum(c*factorial(i+j+l-1) for l, c in enumerate(coeff))
                    if i != j else 0 for j in ids] for i in ids])
    ids = range(n)
    skew = [[sum(c*d*(ordered(i+l, j+r)-ordered(j+r, i+l))
                 for l, c in enumerate(coeff) for r, d in enumerate(coeff))
             for j in ids] for i in ids]
    if n % 2:
        skew = border(skew, [sum(c*factorial(i+l) for l, c in enumerate(coeff)) for i in ids])
    return (-1)**(n*(n-1)//2)*pf(skew)


def moment_checks():
    ratios, bounds = 0, 0
    for beta in (1, 4):
        for n in range(1, 7):
            base = shifted_normalizer(beta, n, 0, 0)
            assert base > 0
            shape = n+beta*n*(n-1)//2
            for a in range(6):
                full = shifted_normalizer(beta, n, a, 0)
                expected = prod(1+r+Q(beta*i, 2) for r in range(a) for i in range(n))
                assert full == base*expected
                ratios += 1
                for wall in (1, 2*beta*n):
                    shifted = shifted_normalizer(beta, n, a, wall)
                    assert base*wall**(n*a) <= shifted <= base*(wall+Q(shape+n*a, n))**(n*a)
                    if a == 0:
                        assert shifted == base
                    bounds += 1
    return ratios, bounds


if __name__ == "__main__":
    tests, sharp = gram_checks()
    ratios, bounds = moment_checks()
    print(f"{tests} Gram bounds, {sharp} sharp exceptional-row controls, "
          f"{row_checks()} row expansions, {ratios} partition ratios, {bounds} shifted moments")
