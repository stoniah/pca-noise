"""Independent exact grid tests in the monomial symmetric basis, for degrees 0 to 6."""

from functools import lru_cache
from itertools import combinations_with_replacement
from math import gcd


def partitions(weight, lower=1):
    if weight == 0:
        yield ()
    for i in range(lower, weight+1):
        for rest in partitions(weight-i, i):
            yield (i,)+rest


def rank(rows):
    """Integer row elimination over the rationals. No modular rank assumption."""
    pivots = {}
    for row in rows:
        a = list(row)
        for j in range(len(a)):
            if not a[j]:
                continue
            if j not in pivots:
                pivots[j] = a
                break
            b = pivots[j]
            a = [b[j]*x-a[j]*y for x, y in zip(a, b)]
            factor = gcd(*a)
            if factor > 1:
                a = [x//factor for x in a]
    return len(pivots)


def check(l):
    d = 2*l
    basis = [p for k in range(d+1) for p in partitions(k)]
    indices = {p: i for i, p in enumerate(basis)}
    # Either the first variable is absent, or it receives one distinct part.
    remove = [[(i, indices[p[:j]+p[j+1:]]) for j, i in enumerate(p)
               if j == 0 or p[j-1] != i] for p in basis]

    @lru_cache(None)
    def table(nodes):
        if not nodes:
            return (1,)+(0,)*(len(basis)-1)
        other = table(nodes[1:])
        x = nodes[0]
        return tuple(v + sum(x**i * other[j] for i, j in terms)
                     for v, terms in zip(other, remove))

    # Symmetry allows one row per sorted input, including repetitions.
    space = [table(y) for y in combinations_with_replacement(range(d+1), d)]
    assert rank(space) == len(basis)
    defects = []
    for u in range(1, l+1):
        for y in combinations_with_replacement(range(d-1), d-2):
            defects.append([a-b for a, b in zip(table((u, -u)+y), table(y))])
            if u == l and y == (0,)*(d-2):
                before_last = rank(defects[:-1])
    full_rank = rank(defects)
    assert len(basis)-full_rank == sum(all(i % 2 for i in p) for p in basis)
    if l:
        # The last radius is necessary before imposing the dilation pattern.
        assert before_last < full_rank
        top = indices[(1,)*d]
        assert table((1, -1)+(1,)*(d-2))[top] == -1
        assert table((1,)*(d-1))[top] == 0
    # Independently impose dilation using ordinary degrees and the empty value.
    allowed = [i for i, p in enumerate(basis)
               if (d-sum(p)) % 3 == 0 and (p or not l)]
    residual = len(allowed) - rank([[row[i] for i in allowed] for row in defects])
    assert residual == sum(all(r % 2 for r in basis[i]) for i in allowed)
    print(f"d={d}: {len(space)} grids, {len(basis)} columns, {len(defects)} pair rows, "
          f"rank {full_rank}, {residual} after all tests")
    table.cache_clear()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled")
    for order in range(4):
        check(order)
