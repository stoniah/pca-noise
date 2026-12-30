"""Exact finite checks for sparse-frames.md and haar-forest.md.

Columns are nonzero and orthogonal, stored before normalization.
No floating point calculations are used.
"""
from itertools import product


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def systems(n):
    # All ternary columns perpendicular to the constant, up to sign.
    pool = [v for v in product((-1, 0, 1), repeat=n)
            if sum(v) == 0 and next((x for x in v if x), 0) > 0]

    def extend(prefix, tail):
        yield prefix
        for i, v in enumerate(tail):
            yield from extend(prefix + [v], [u for u in tail[i+1:] if not dot(u, v)])

    return extend([], pool)


def forest(cols, c):
    """Recognize the binary forest directly, without using the dyadic bound."""
    nodes = {frozenset([i]) for i in range(len(c))}
    for v in sorted(cols, key=lambda x: sum(map(bool, x))):
        support = frozenset(i for i, x in enumerate(v) if x)
        children = [node for node in nodes if node & support]
        if len(children) != 2 or children[0] | children[1] != support:
            return False
        for child in children:
            j = min(child)
            if any(v[k]*c[j] != v[j]*c[k] for k in child):
                return False
        nodes.difference_update(children)
        nodes.add(support)
    return True


def check(cols, n, c=None):
    assert all(dot(x, x) and all(not dot(x, y) for y in cols[:i])
               for i, x in enumerate(cols))
    d = len(cols)
    m = n-d
    rows = list(zip(*cols)) if d else [()] * n
    supports = [frozenset(j for j, a in enumerate(row) if a) for row in rows]
    scale = 1 << d
    weights = [scale >> len(s) for s in supports]
    kept = [0]*n
    marks = [0]*n
    selected = [0]*n
    strict = False
    if c is not None:
        assert min(c) > 0 and all(not dot(x, c) for x in cols)
    for signs in product((-1, 1), repeat=d):
        neg = [sum(1 << j for j in support if row[j]*signs[j] < 0)
               for row, support in zip(rows, supports)]
        marked = {i for i, s in enumerate(supports)
                  if s and neg[i].bit_count() in (0, len(s))}
        count = len(marked)
        for i in marked:
            marks[i] += 1
        components = 0
        while marked:
            root = min(marked)
            kept[root] += 1
            components += 1
            todo = [root]
            marked.remove(root)
            while todo:
                i = todo.pop()
                neighbors = {j for j in marked if supports[i] & supports[j]}
                marked.difference_update(neighbors)
                todo.extend(neighbors)
        assert count - components <= m
        if c is None:
            continue
        for i, mask in enumerate(neg):
            selected[i] += mask == 0
        for b in range(1, scale):
            assert sum(bool(mask & b) for mask in neg) >= b.bit_count()
        extra = sum(max(0, neg.count(1 << j)-1) for j in range(d))
        assert neg.count(0)+extra <= m
        strict |= extra > 0
    assert marks == [2*w if s else 0 for s, w in zip(supports, weights)]
    assert sum(marks)-sum(kept) <= m*scale
    for j in range(d):
        assert sum(k for k, s in zip(kept, supports) if j in s) <= scale
    if c is None:
        return
    assert selected == weights
    penalty = sum(max(0, sum(w for w, s in zip(weights, supports) if j in s)-scale)
                  for j in range(d))
    assert sum(weights)+penalty <= m*scale
    assert (sum(weights) == m*scale) == forest(cols, c)
    return int(sum(weights) == m*scale), int(penalty > 0), int(strict)


def connected_square(n):
    # Alternating layers of disjoint Hadamard pairs, up to normalization.
    basis = [tuple(int(i == j) for j in range(n)) for i in range(n)]
    for shift in (0, 1):
        for i in range(shift, n, 2):
            j = (i+1) % n
            x, y = basis[i], basis[j]
            basis[i] = tuple(a+b for a, b in zip(x, y))
            basis[j] = tuple(a-b for a, b in zip(x, y))
    assert all(sum(map(bool, row)) == 4 for row in basis)
    seen = {0}
    for _ in range(n):
        seen.update(j for j in range(n) if any(dot_abs(basis[i], basis[j]) for i in list(seen)))
    assert len(seen) == n
    return basis


def dot_abs(x, y):
    return sum(abs(a*b) for a, b in zip(x, y))


def main():
    stats = [check(cols, n, [1]*n) for n in range(1, 7) for cols in systems(n)]
    print("Ternary systems, dyadic equality, positive penalty, some overload:",
          len(stats), *map(sum, zip(*stats)))
    for n in (6, 8, 10):
        cols = connected_square(n)
        for d in range(1, n+1):
            check(cols[:d], n)
    for n in range(2, 11):
        # A highly unbalanced tree and some singleton roots, with unequal c.
        c = list(range(1, n+1))
        cols = []
        for j in range(1, n):
            cols.append(tuple([k*c[j] for k in c[:j]] + [-dot(c[:j], c[:j])] + [0]*(n-j-1)))
            assert check(cols, n, c)[0]
    print("24 alternating pair systems and 45 weighted forests passed")


if __name__ == "__main__":
    main()
