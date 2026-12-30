"""Exact unsquared checks of signed pins, skew inverse and translation identity."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, prod


def transpose(a):
    return list(map(list, zip(*a, strict=True)))


def mm(a, b):
    cols = transpose(b)
    return [[sum(x*y for x, y in zip(row, col, strict=True)) for col in cols] for row in a]


def border(a, last):
    return [row+[v] for row, v in zip(a, last, strict=True)] + [[-v for v in last]+[0]]


def check_inverse(a, b):
    assert mm(a, b) == [[int(i == j) for j in range(len(a))] for i in range(len(a))]


def pfaffians(a):
    @lru_cache(None)
    def pf(indices):
        if not indices:
            return 1
        return sum((-1)**(j+1)*a[indices[0]][indices[j]]*pf(indices[1:j]+indices[j+1:])
                   for j in range(1, len(indices)))
    return pf


def signed_pins(n):
    # Decreasing sites, descending monomial powers. Every maximal minor is positive.
    sites = range(n+4)
    x = [(n+4-i)**2 for i in sites]
    weights = [1+i % 3 for i in sites]
    b = [[weights[i]*x[i]**j for j in reversed(range(n))] for i in sites]
    a = [sum(col) for col in transpose(b)]
    j0 = [[sum(b[r][i]*b[s][j]-b[r][j]*b[s][i] for r, s in combinations(sites, 2))
           for j in range(n)] for i in range(n)]
    if n % 2:
        j0 = border(j0, a)
    ids = tuple(range(len(j0)))
    pf = pfaffians(j0)
    mass = pf(ids)
    inv = [[Q(0)]*len(ids) for _ in ids]
    for i, j in combinations(ids, 2):
        c = Q((-1)**(i+j)*pf(tuple(k for k in ids if k not in (i, j))), mass)
        inv[i][j], inv[j][i] = c, -c
    check_inverse(j0, inv)
    vectors = [row+[0]*(n % 2) for row in b]+[([0]*n+[1]) if n % 2 else a]
    kernel = mm(mm(vectors, inv), transpose(vectors))
    pin_pf = pfaffians(kernel)

    # Sum every signed subset of ranks by enumerating all configurations.
    target = {}
    for config in combinations(sites, n):
        value = prod(weights[i] for i in config)*prod(x[i]-x[j] for i, j in combinations(config, 2))
        for mask in range(1 << n):
            ranks = [k for k in range(n) if mask >> k & 1]
            pin = tuple(config[k] for k in ranks)
            sign = (-1)**sum(k+1 for k in ranks)
            target[pin] = target.get(pin, 0)+sign*value
    assert target[()] == mass
    count = 0
    for m in range(n+3):
        for pin in combinations(sites, m):
            key = pin+(len(sites),)*(m % 2)
            assert pin_pf(key)*mass == target.get(pin, 0)
            count += 1
    assert target[(0,)] < 0 and target[(0, 1)] < 0
    return count


def rising(a, i):
    return prod((a+j for j in range(i)), start=Q(1))


def angular(i, j, d):
    # x=r(1+t), y=r(1-t), t>0. Only odd powers survive antisymmetrization.
    eta = Q(d+1, 2)
    result = Q(0)
    for k in range(1, i+j+1, 2):
        coef = sum((-1)**b*comb(i, k-b)*comb(j, b) for b in range(min(k, j)+1))
        m = (k-1)//2
        result += 2*coef*factorial(m)/rising(eta, m+1)
    return factorial(d+i+j)*result


def laguerre_inverse(n, d):
    # For even d the skew moments are rational despite half powers in each wave.
    eta = Q(d+1, 2)
    idx = range(n)
    mono = [[angular(i, j, d) for j in idx] for i in idx]
    basis = [[Q((-1)**j*comb(i+d, i-j), factorial(j)) if j <= i else Q(0)
              for j in idx] for i in idx]
    skew = mm(mm(basis, mono), transpose(basis))
    inv = [[Q(0)]*n for _ in idx]
    for i in range(1, n):
        inv[i][i-1] = Q(factorial(i), 4*factorial(i-1+d))
        inv[i-1][i] = -inv[i][i-1]
    # Scale the border by the reciprocal of 2^eta Gamma(eta).
    marginal = mm(basis, [[2**i*rising(eta, i)] for i in idx])
    m = n//2
    if n % 2:
        c = factorial(m)/rising(eta, m)
        check_inverse(border(skew, [row[0] for row in marginal]),
                      border(inv, [0]*(n-1)+[-c]))
    else:
        check_inverse(skew, inv)
        c = -rising(Q(1, 2), m)/(2*factorial(d)*rising(1+Q(d, 2), m-1))
        assert mm(inv, marginal) == [[0]]*(n-1)+[[-c]]


def translation(i, d):
    # Independent coefficient comparison in b_i, b_{i-1}, b_i/x, b_{i-1}/x.
    a, s, k = i+d, 2*i+d, d*d-1
    y, z = [1, 0, 0, 0], [0, 1, 0, 0]
    dy, dz = [-1, 0, s-1, -2*a], [0, 1, 2*i, -s-1]  # twice the derivative
    u, v = [s+1, 0, -k, 0], [0, s-1, 0, -k]
    for j, l in combinations(range(4), 2):
        def w(p, q):
            return p[j]*q[l]-q[j]*p[l]
        assert i*w(u, dy)-a*w(v, dz) == 2*i*a*(w(dy, z)+w(y, dz))


def count_branches():
    # Point masses span every law on this support. Accumulate the two
    # products one rank at a time, independently of the paired formula.
    count = 0
    for a, b, d in ((0, 1, 1), (1, 0, 1), (3, 4, 5), (5, 12, 13)):
        for z in {Q(a, d), -Q(a, d)}:
            for w in {Q(b, d), -Q(b, d)}:
                plus = minus = Q(1)
                for k in range(65):
                    odd = z**(k-1) if k % 2 else Q(0)
                    assert minus - plus == 2*w*odd
                    assert (plus + minus)/2 + (z-1)*odd == z**k
                    if w:
                        # The discarded numerator z has exactly this error.
                        assert (plus + minus)/2 + z*(minus - plus)/(2*w) - z**k == odd
                    sign = (-1)**(k+1)
                    plus *= 1 + sign*w
                    minus *= 1 - sign*w
                    count += 1
    return count


def unordered_pairs():
    # The manuscript uses unordered pairs. Lean uses ordered distinct pairs.
    count = 0
    for m in range(13):
        x = [Q((-1)**i*(i+1), i+2) for i in range(m)]

        def power(j):
            return sum(a**j for a in x)

        for k in range(1, 26, 2):
            pairs = 2*sum((a**k-b**k)/(a-b) - (a**k+b**k)/(a+b)
                          for a, b in combinations(x, 2))
            assert pairs + (k-1)*power(k-1) == 2*sum(
                power(j)*power(k-1-j) for j in range(1, k-1, 2))
            count += 1
    return count


def run():
    print(unordered_pairs(), "unordered pair cancellations passed")
    print(count_branches(), "count reconstructions and endpoint checks passed")
    print(sum(signed_pins(n) for n in range(2, 8)), "signed subset checks passed")
    for n in range(2, 13):
        for d in (0, 1, 2, 3, 10, 31):
            laguerre_inverse(n, d)
    print("66 direct skew inverses and borders passed")
    for i in range(1, 13):
        for d in (Q(-19, 10), Q(-1), Q(-1, 3), Q(0), Q(1), Q(5), Q(25, 2)):
            translation(i, d)
    print("84 translation checks passed")


if __name__ == "__main__":
    run()
