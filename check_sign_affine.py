"""Exact checks for edge-sign-affine.md. Standard library only, no optimization flags."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, prod

from check_edge_signs import moment
from check_orbit_sharp import pairing_counts


def odd(k):
    return prod(range(1, k, 2))


def doubled(limit):
    """Count by the component through label one, independent of the slot recursion."""
    all_rows = [Counter({0: 1})]
    connected = [Counter()]
    components = [Counter({(0, 0): 1})]
    for k in range(1, limit+1):
        # a first-copy internal pairs, a second-copy internal pairs, the rest across.
        rows = Counter()
        for a in range(k+1):
            half = sum((-1)**j*comb(k, j)*comb(2*k-2*j, 2*a-2*j)*odd(2*a-2*j)
                       for j in range(a+1))
            rows[a] = half**2*factorial(2*k-2*a)
        assert sum(rows.values()) == sum((-1)**j*comb(2*k, j)*odd(4*k-2*j)
                                         for j in range(2*k+1))
        all_rows.append(rows)
        one = rows.copy()
        for j in range(1, k):
            for a, x in connected[j].items():
                for b, y in all_rows[k-j].items():
                    one[a+b] -= comb(k-1, j-1)*x*y
        assert min(one.values()) >= 0
        connected.append(+one)
        tally = Counter()
        for j in range(1, k+1):
            for a, x in connected[j].items():
                for (b, c), y in components[k-j].items():
                    tally[a+b, c+1] += comb(k-1, j-1)*x*y
        components.append(tally)
        assert sum(tally.values()) == sum(rows.values())
        if k <= 5:
            assert tally == pairing_counts(k)
        assert max(a+b for a, b in tally) == k+k//2
        if k == 7:
            print("Seven doubled slots:", sum(tally.values()), "pairings, max a+b = 10")


def partitions(k):
    if not k:
        yield ()
    else:
        for word in partitions(k-1):
            for c in range(max(word, default=-1)+2):
                yield word+(c,)


@lru_cache(None)
def diagonal(n):
    # Squared coordinates of a unit column are Dirichlet with all shapes 1/2.
    # X is the centered vector scaled to be isotropic on the zero-sum subspace.
    d = n-1
    scale2 = Q(n*(n+2), 2)

    def center(word):
        return sum((-Q(1, n))**(len(word)-j) *
                   sum(moment(n, Q(1, 2), sub) for sub in combinations(word, j))
                   for j in range(len(word)+1))

    def power(k):
        return scale2**k*sum(prod(range(n-max(w), n+1))*center(w)**2
                             for w in partitions(k))

    assert power(1) == 0 and power(2) == d
    r2 = scale2**2*(n*center((0,)*4)+n*d*center((0, 0, 1, 1)))/d**2
    assert r2 == 1+Q(6*n*n, (n-1)*(n+4)*(n+6))
    return r2, power(3)/d**2, power(4)/d**2  # E r², E Y³/sqrt(d), E Y⁴


def repeats(n, p):
    """Compare support projections with four-edge words, including short designs."""
    d = n-1
    r2, skew, kurt = diagonal(n)
    pairs, triples, quads = (comb(p, k) for k in (2, 3, 4))
    # Multiply all variances by the square of the number of pairs.
    singleton = p*(p-1)**2*(r2-1)
    pair = pairs*(kurt-2*r2+1+4*(p-2)*skew+Q(4*(p-2)**2, d))
    triple = 4*triples*(3*r2-Q(3, d)+6*skew)
    disjoint = 4*quads*(3+Q(6, d))
    assert min(singleton, pair, triple, disjoint) >= 0
    fourth = (pairs*kurt+18*(triples*r2+quads)+36*triples*skew+Q(72*quads, d))
    assert fourth-pairs**2 == singleton+pair+triple+disjoint
    return (singleton+pair+triple)/pairs**2


def direct(n, p):
    # Sum all four-edge words over actual vertices. Use exact Dirichlet moments
    # after expanding each centered scalar product, independent of the counts.
    pairs = tuple(combinations(range(p), 2))
    q = Q(n*(n+2), 2)

    @lru_cache(None)
    def word(edges):
        ans = 0
        for labels in product(range(-1, n), repeat=len(edges)):
            terms = [[] for _ in range(p)]
            for (i, j), a in zip(edges, labels):
                if a >= 0:
                    terms[i].append(a)
                    terms[j].append(a)
            ans += (-Q(1, n))**labels.count(-1)*prod(
                moment(n, Q(1, 2), tuple(sorted(t))) for t in terms)
        return ans*q**len(edges)/(n-1)**(len(edges)//2)

    counts = Counter()
    for i, j in product(pairs, repeat=2):
        if set(i) & set(j):
            counts[tuple(sorted((i, j)))] += 1
    assert sum(c*word(k) for k, c in counts.items()) == len(pairs)
    val = sum(c*d*word(tuple(sorted(k+l))) for k, c in counts.items()
              for l, d in counts.items())
    assert val/len(pairs)**2-1 == repeats(n, p)


def main():
    doubled(10)
    for args in [(2, 3), (3, 4), (4, 3)]:
        direct(*args)
    shapes = list(product((2, 3, 5, 16, 51, 128, 1000), (2, 3, 4, 5, 12, 100, 401)))
    for n, p in shapes:
        repeats(n, p)
    for p in (500000, 1000000, 2000000):
        n = 1000000
        assert abs(n*repeats(n, p)-8-8*Q(n, p)) < Q(1, 500)
    print("Projected square: 3 direct Dirichlet sums, 49 shape checks, 3 large sizes")
    for d in (4, 5, 6):
        for k in range(2, d+1):
            exponent = Q((d+1)//2, 2)+Q(d-k, 2)+Q(1, 3)
            if (d, k) != (4, 4):
                assert exponent > Q(5, 3)
    print("Harmonic remainder exponents passed")


if __name__ == "__main__":
    main()
