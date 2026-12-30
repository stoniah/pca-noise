"""Independent finite checks. No external dependencies or floating point."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb

from bounds import (budget_rank, dimensions, exact_bound, fixed_tail,
                    mc_bound, power_sums, sizes)


def subsets(mask):
    s = mask
    while True:
        yield s
        if not s:
            return
        s = (s - 1) & mask


def check_graphs():
    # Build the actual row/column orbit of the positive signing under all
    # 2^6 choices of vertex signs. This calculation uses no spanning trees.
    grid = list(product(range(3), repeat=2))
    switches = {sum((bits[i] ^ bits[3+j]) << k
                    for k, (i, j) in enumerate(grid))
                for bits in product(range(2), repeat=6)}

    def edges(mask):
        return {edge for k, edge in enumerate(grid) if mask >> k & 1}

    pairs = 0
    for support in range(512):
        orbit = {s & support for s in switches}
        label = {}
        for x in subsets(support):
            if x not in label:
                for s in orbit:
                    label[x ^ s] = x
        for bad in subsets(support):
            clean = support ^ bad
            # Fixed affected signs all positive. Other fixed patterns
            # translate every orbit by the same XOR, permuting the counts.
            counts = Counter(label[x] for x in subsets(clean))
            m, length = sizes(*dimensions(edges(support), edges(bad)))
            assert len(set(label.values())) == m
            assert len(counts) == length and len(set(counts.values())) == 1
            # Adaptive signs can place an observation in a given orbit iff
            # the clean pattern is in its projection. All orbits translate.
            _, length2 = sizes(*dimensions(edges(support), edges(bad), adaptive=True))
            assert len({s & clean for s in orbit}) * length2 == 2**clean.bit_count()
            pairs += 1
    assert pairs == 3**9
    print(f"Orbit checks passed for {pairs} support/mask pairs in both models")


def band(x):
    # For rows of x compute tI - X X^T, then use Sylvester's criterion.
    def below(t):
        mat = [[t * (i == j) - sum(a*b for a, b in zip(row, col))
                for j, col in enumerate(x)] for i, row in enumerate(x)]
        (a, b, c), (d, e, f), (g, h, k) = mat
        det = a*(e*k - f*h) - b*(d*k - f*g) + c*(d*h - e*g)
        assert a > 0 and a*e > b*d and det != 0
        return det > 0

    return int(not below(160)) + int(not below(168))


def check_witness():
    # All raw sign patterns, without conditioning the first row or column.
    magnitudes = [4]*11 + [1]
    result = {}
    for mask in range(4096):
        x = [(-a if mask >> i & 1 else a) for i, a in enumerate(magnitudes)]
        result[mask] = band([x[:4], x[4:8], x[8:]])
    assert Counter(result.values()) == {2:64, 1:64, 0:3968}
    # Generate the affected signs from independent row and column signs.
    law = Counter()
    for bits in product(range(2), repeat=8):
        mask = sum((bits[k//4] ^ bits[3 + k%4]) << k for k in range(11))
        law[mask | (bits[7] << 11)] += 1
    assert len(law) == 128 and set(law.values()) == {2}
    assert set(law) == {x for x in result if result[x] >= 1}
    for triple in combinations(range(12), 3):
        patterns = Counter(tuple(x >> i & 1 for i in triple) for x in law)
        assert len(patterns) == 8 and set(patterns.values()) == {16}
    assert fixed_tail(1, 11, lambda g,b: result[(g<<11) | b] >= 1) == 1
    assert fixed_tail(1, 11, lambda g,b: result[(g<<11) | b] == 2) == Q(1,2)
    assert exact_bound(6,5,Q(1,20)) == 1
    assert mc_bound(6,5,19,0) == (Q(63,64)**19 + Q(62,64)**19)/2
    print("3x4 witness passed for all 4096 signings, both cutoffs and all 220 triples")


def check_controls():
    # One affected cell on a square. Balance requires that its sign be
    # the product of the other three. Using the wrong model changes the answer.
    def balanced(g, b):
        return (g.bit_count() + b) % 2 == 0
    assert fixed_tail(3, 1, balanced) == Q(1,2)
    assert fixed_tail(3, 1, balanced, adaptive=True) == 1
    square = set(product(range(2), repeat=2))
    assert dimensions(square, {(0,0)}) == (1,0)
    assert dimensions(square, {(0,0)}, adaptive=True) == (1,1)
    # A forest gives a constant statistic and no strict rejection.
    assert exact_bound(0,0,Q(99,100)) == mc_bound(0,0,19,0) == 0
    assert [budget_rank(t) for t in range(12)] == [0,0,0,0,1,1,2,2,3,4,4,5]
    for t in range(1,101):
        # Independent check by optimizing the size of a rectangular box.
        rank = max(t+1-i-(t+i-1)//i for i in range(1,t+1))
        assert budget_rank(t) == rank
    print("Forest, adaptive square and budget checks passed")


def check_monte_carlo():
    # Evaluate the binomial probabilities by direct counts, without
    # polynomial expansion or the recursive formula for power sums.
    for n in range(1,25):
        assert power_sums(n,12) == [sum(j**p for j in range(1,n+1)) for p in range(13)]
    checks = 0
    for r in range(7):
        for d in range(r+1):
            m, length = sizes(r,d)
            for draws in (1,2,3,5,9,19):
                cumulative = 0
                for h in range(draws+1):
                    cumulative += sum(comb(draws,h) * j**h * (m-j)**(draws-h)
                                      for j in range(1,length+1))
                    assert mc_bound(r,d,draws,h) == Q(cumulative, length*m**draws)
                    checks += 1
    print(f"Exact Monte Carlo formula passed {checks} comparisons")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled")
    check_graphs()
    check_witness()
    check_controls()
    check_monte_carlo()
