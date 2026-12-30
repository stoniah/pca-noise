"""Signed subsets used in power.md. Only the standard library is needed."""
from itertools import combinations, product
from operator import index


def orbit(m, s):
    """Generate vectors in lexicographic upper-triangle order, one per template."""
    m, s = index(m), index(s)
    if not 2 <= s <= m:
        raise ValueError("need 2 <= s <= m")
    edges = list(combinations(range(m), 2))
    for support in combinations(range(m), s):
        # Simultaneously reversing all signs has no effect on the edges.
        for word in product((1, -1), repeat=s-1):
            signs = dict(zip(support, (1, *word)))
            yield tuple(signs.get(i, 0)*signs.get(j, 0) for i, j in edges)
