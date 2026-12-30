"""Exact integer stress test of the spectral order, using only 3 by 3 matrices."""
from itertools import product


def floor_squared_norm(x):
    """Integer part of the largest eigenvalue of X X^T, via positive definiteness."""
    (a,b,c), (_,e,f), (_,_,k) = [
        [sum(u*v for u,v in zip(row,col)) for col in x] for row in x
    ]
    lo, hi = 0, a+e+k+1
    while lo+1 < hi:
        t = (lo+hi)//2
        u,v,w = t-a,t-e,t-k
        minor = u*v-b*b
        det = minor*w-u*f*f-v*c*c-2*b*c*f
        if u>0 and minor>0 and det>0:
            hi = t
        else:
            lo = t
    return lo


def tree_chords(edges):
    # Grow a tree one vertex at a time, independently of the union-find code.
    vertices = {0}
    tree = []
    while len(vertices)<6:
        edge = next(((i,j) for i,j in edges
                     if (i in vertices) != (j+3 in vertices)), None)
        if edge is None:
            return None
        tree.append(edge)
        vertices.update([edge[0],edge[1]+3])
    return tree, [e for e in edges if e not in tree]


def check_order(tree, chords):
    q = 1 + 8*6**13
    r = len(chords)
    x = [[0]*3 for _ in range(3)]
    for i,j in tree:
        x[i][j] = q**r
    previous = None
    for signs in product([1,-1], repeat=r):
        for index, ((i,j),sign) in enumerate(zip(chords,signs)):
            x[i][j] = sign*q**(r-index-1)
        value = floor_squared_norm(x)
        if previous is not None and value >= previous:
            raise AssertionError((tree,chords,signs,value,previous))
        previous = value


if __name__ == "__main__":
    grid = list(product(range(3), repeat=2))
    tested = words = 0
    for mask in range(512):
        support = [e for k,e in enumerate(grid) if mask >> k & 1]
        parts = tree_chords(support)
        if parts is None:
            continue
        tree, chords = parts
        check_order(tree,chords)
        tested += 1
        words += 2**len(chords)
    if tested != 205:
        raise AssertionError(tested)
    print(f"Strict spectral order passed for {words} sign words on {tested} connected 3x3 supports")
