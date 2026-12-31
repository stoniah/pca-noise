"""Exact two-column and smoothing controls for edge-dependence.md."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
from math import comb, factorial, prod


def traces(n, kind, degree):
    # Enumerate permutations. Given a cycle, the product of its signs
    # is fair, with exactly 2^(length-1) preimages.
    size = n + (kind == "centered")
    choices = (tuple(range(n)),) if kind == "signs" else permutations(range(size))
    counts = Counter()
    for perm in choices:
        unused = set(range(size))
        lengths = []
        while unused:
            j = min(unused)
            m = 0
            while j in unused:
                unused.remove(j)
                j = perm[j]
                m += 1
            lengths.append(m)
        bits = [1] if kind == "centered" else [1, -1]
        for signs in product(bits, repeat=len(lengths)):
            cycles = tuple(sorted(zip(lengths, signs)))
            counts[cycles] += len(bits)**(size-len(lengths))
    total = sum(counts.values())
    assert total == (1 if kind == "signs" else factorial(size))*len(bits)**size
    for cycles, mult in counts.items():
        t = [sum(k*s**(j//k) for k, s in cycles if j % k == 0)
             - (kind == "centered") for j in range(degree+1)]
        assert t[0] == n
        # Power traces of (g+g^T)/2. Negative powers have the same trace.
        yield Q(mult, total), [Q(sum(comb(j, k)*t[abs(2*k-j)]
                                     for k in range(j+1)), 2**j)
                                for j in range(degree+1)]


def cosine(n, kind, degree):
    # c = U^T g U. Gaussianize U, compute moments by differentiating
    # det(I-2tH)^(-1/2), then remove the independent radius.
    out = [Q(0)]*(degree+1)
    for weight, tr in traces(n, kind, degree):
        b = [Q(1)]
        for j in range(1, degree+1):
            b.append(sum(2**(k-1)*tr[k]*b[j-k] for k in range(1, j+1))/j)
        for j, a in enumerate(b):
            out[j] += weight*factorial(j)*a/prod(n+2*i for i in range(j))
    assert out[0] == 1
    return out


def moments(c, n):
    @lru_cache(None)
    def pair(i, j, k):
        if not i and not j:
            return c[k]
        if i < j:
            return pair(j, i, k)
        same = (i-1)*pair(i-2, j, k) if i > 1 else 0
        cross = j*pair(i-1, j-1, k+1) if j else 0
        return (same+cross)/(n+i+j-2)
    return lambda i, j: pair(i, j, 0)


def ranks(n, kind, degree):
    if kind == "signs":
        gens = [2]*(n-1)
    elif kind == "centered":
        gens = range(3, n+2)
    else:
        gens = range(4, 2*n+1, 2)
    a = [1]+[0]*degree
    for k in gens:
        for i in range(k, degree+1):
            a[i] += a[i-k]
    return a


def verify(n, kind, degree):
    mom = moments(cosine(n, kind, degree), n)
    mult = ranks(n, kind, degree)
    basis = []
    # Orthogonalize powers of the squared cosine under its fresh law.
    def inner(x, y, joint=False):
        return sum(a*b*(mom(i, j) if joint else mom(i+j, 0))
                   for i, a in x.items() for j, b in y.items())

    for k in range(0, degree+1, 2):
        f = {k: Q(1)}
        for e in basis:
            u = inner(f, e)/inner(e, e)
            for i, a in e.items():
                f[i] = f.get(i, 0)-u*a
        basis.append(f)
    for i, x in enumerate(basis):
        k = 2*i
        dim = comb(n+k-1, k)-(comb(n+k-3, k-2) if k else 0)
        for j, y in enumerate(basis):
            assert inner(x, y, True) == (Q(mult[k], dim)*inner(x, x) if i == j else 0)
    return len(basis)**2


def smoothing():
    # A signed reproducing kernel and an exact check of the first lost power.
    def moment(j):
        if j % 2:
            return Q(0)
        return sum((-1)**i*comb(4, i)*Q(2, 1+j+2*i) for i in range(5))

    rows = [[moment(2*i+2*j) for j in range(8)]+[Q(i == 0)] for i in range(8)]
    for i, row in enumerate(rows):
        pivot = row[i]
        rows[i] = [v/pivot for v in row]
        for j, a in enumerate(rows):
            if i != j:
                rows[j] = [v-a[i]*b for v, b in zip(a, rows[i])]
    coeff = [r[-1] for r in rows]
    assert coeff[0] > 0 and min(coeff) < 0
    m = [sum(c*moment(j+2*i) for i, c in enumerate(coeff)) for j in range(17)]
    assert m[:16] == [1]+[0]*15 and m[-1] < 0
    return m[-1]


if __name__ == "__main__":
    count = sum(verify(n, k, 12) for n in (3, 4, 5, 6)
                for k in ("signs", "centered", "signed"))
    print(f"Replica cross moments: {count} entries, first kernel error {smoothing()}")
