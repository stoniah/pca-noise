"""Exact finite ingredients for power.md. No simulation or external libraries."""
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb

from factor_orbit import orbit


def check_orbit(m, s):
    edges = list(combinations(range(m), 2))
    templates = list(orbit(m, s))
    k = comb(s, 2)
    assert len(set(templates)) == len(templates) == comb(m, s)*2**(s-1)
    # Independent construction includes global sign reversals.
    expected = set()
    for word in product((-1, 0, 1), repeat=m):
        if sum(x*x for x in word) == s:
            expected.add(tuple(word[i]*word[j] for i, j in edges))
    assert set(templates) == expected
    for v in templates:
        assert sum(x*x for x in v) == k
    for i, col in enumerate(zip(*templates)):
        assert sum(col) == 0
        for j in range(len(edges)):
            total = sum(v[i]*v[j] for v in templates)
            assert total*len(edges) == (len(templates)*k if i == j else 0)

    if m >= 3:
        # Same top eigenvalue 2 along two boundary points with t=0,1.
        # Evaluate the unnormalized mixture at delta=log(2).
        def score(t):
            shift = {(0, 1): 2, (0, 2): t, (1, 2): -t}
            x = [shift.get(edge, 0) for edge in edges]
            return sum(Fraction(2)**sum(a*b for a, b in zip(x, v)) for v in templates)
        assert score(-1) == score(1) > score(0)
        # Derivative ratios divided by delta at exp(delta*x0)=2.
        # Work with twice the weight on each template to keep integer sums.
        def weighted(*pairs):
            indices = [edges.index(pair) for pair in pairs]
            return sum(2**(1+v[0])
                       * v[indices[0]] * (v[indices[1]] if len(indices) == 2 else 1)
                       for v in templates)
        dx = weighted((0, 1))
        p = Fraction(s-2, m-2)
        assert dx > 0 and weighted((0, 2)) == weighted((1, 2)) == 0
        assert weighted((0, 2), (1, 2)) == dx*p
        assert 3*weighted((0, 2), (0, 2)) == dx*(4+p)
        if m >= 4:
            disjoint = Fraction((s-2)*(s-3), (m-2)*(m-3))
            assert 3*weighted((2, 3), (2, 3)) == dx*(4+disjoint)
    return len(templates)


def check_average(m, s):
    # Check every column of the linear averaging map on edge coordinates.
    edges = list(combinations(range(m), 2))
    total = [[0]*len(edges) for _ in edges]
    count = 0
    for perm in permutations(range(s)):
        p = perm + tuple(range(s, m))
        for signs in product((-1, 1), repeat=m-s):
            eps = (1,)*s+signs
            for i, (j, k) in enumerate(edges):
                target = edges.index(tuple(sorted((p[j], p[k]))))
                total[target][i] += eps[j]*eps[k]
            count += 1
    for i, (_, k) in enumerate(edges):
        for j, (_, l) in enumerate(edges):
            assert comb(s, 2)*total[i][j] == (count if max(k, l) < s else 0)


if __name__ == "__main__":
    visited = 0
    for m in range(2, 8):
        for s in range(2, m+1):
            visited += check_orbit(m, s)
            check_average(m, s)
    print(f"Signed subset checks: {visited:,} templates over 21 (m,s) choices")
