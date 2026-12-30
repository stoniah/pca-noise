"""Exact finite tests for direction-audit.md and half-certificate.md."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod

from check_directions import dot, normal_moment, signs


def log_bounds(z):
    """Enclose ln(z) for z >= 1 by the atanh series."""
    t = (z-1)/(z+1)
    assert 0 <= t < 1
    x = 2*sum(t**j/j for j in range(1, 24, 2))
    return x, x+2*t**25/(25*(1-t*t))


def check_channel():
    # A non-axis-aligned rectangle on the unit circle, plus a repeated label.
    a, b = (Q(1), Q(0)), (Q(3, 5), Q(4, 5))
    points = [a, (-1, 0), b, (-b[0], -b[1]), a]
    eps = Q(1, 3)
    p = [[(1+s*eps*x[k])/4 for k in range(2) for s in (-1, 1)]
         for x in points]
    assert all(sum(row) == 1 for row in p)
    whole = tuple(range(len(points)))
    pairs = list(combinations(whole, 2))
    rect = whole[:4]
    groups = [whole, rect]+pairs
    data = {}
    for group in groups:
        rows = {i: [Q(0)]*3 for i in group}
        for step in range(4):
            for prefix in product(range(4), repeat=step):
                w = {i: prod((p[i][s] for s in prefix), start=Q(1)) for i in group}
                total = sum(w.values())
                mean = [sum(w[i]*points[i][k] for i in group)/total for k in range(2)]
                for i in group:
                    x, y = [points[i][k]-mean[k] for k in range(2)]
                    for k, v in enumerate([x*x, x*y, y*y]):
                        rows[i][k] += eps**2*w[i]*v/8  # scaled by ln 2
                    # Check the one-step entropy comparison in rational intervals.
                    lo = hi = Q(0)
                    for j, r in enumerate(p[i]):
                        ratio = r*total/sum(w[h]*p[h][j] for h in group)
                        l, u = log_bounds(max(ratio, 1/ratio))
                        lo += r*(l if ratio >= 1 else -u)
                        hi += r*(u if ratio >= 1 else -l)
                    target = eps**2*(x*x+y*y)/4
                    assert target <= lo <= hi <= target/(1-eps**2)
        data[group] = rows
    for larger in (whole, rect):
        for smaller in groups:
            if not set(smaller) < set(larger):
                continue
            x, y, z = [sum(data[larger][i][k]-data[smaller][i][k]
                           for i in smaller) for k in range(3)]
            assert min(x, z, x*z-y*y) >= 0
    assert data[(0, 4)][0] == [0, 0, 0]
    # The finite-time rectangle is not yet scalar on its plane.
    assert sum(row[1] for row in data[rect].values()) != 0


def half_cube(d):
    # Representatives of antipodal pairs, with first coordinate positive.
    vertices = {(1,)+s for s in signs(d-1)}
    for k in range(d):
        edges = set()
        for v in vertices:
            w = tuple((-a if i == k else a) for i, a in enumerate(v))
            y = tuple(w[0]*a for a in w)
            assert y in vertices and y != v
            assert all(v[i]-w[0]*y[i] == 2*v[k]*int(i == k) for i in range(d))
            edges.add(frozenset((v, y)))
        assert len(edges)*2 == len(vertices)
    assert 2*len(vertices) == 2**d


def wick():
    # Expand the full tensor in two correlated Gaussian coordinates.
    I = [[1, 0], [0, 1]]
    R = [[Q(3, 2), 0], [Q(1, 2), 1]]
    cov = [[dot(x, y) for y in R] for x in R]
    scale = (cov[0][0]+cov[1][1])/2
    S = [[cov[i][j]-scale*I[i][j] for j in range(2)] for i in range(2)]
    a, w = [Q(3, 5), Q(4, 5)], [1, 0]
    pairs = list(product(range(2), repeat=2))
    tuples = list(product(range(2), repeat=4))
    T = {}
    for h in tuples:
        mixed = sum(prod((a if j in J else w)[i] for j, i in enumerate(h))
                    for J in combinations(range(4), 2))/Q(6)
        T[h] = 2*prod(a[i] for i in h)+Q(1, 2)*prod(w[i] for i in h)+mixed

    def contract(M):
        return {(i, j): sum(T[i, j, k, l]*M[k][l] for k, l in pairs)
                for i, j in pairs}

    def pair(M, N):
        b = contract(M)
        return sum(b[i, j]*N[i][j] for i, j in pairs)

    def variance(B):
        return sum(x*y*prod(cov[i][j] for i, j in zip(p, q))
                   for p, x in B.items() for q, y in B.items())

    def form(M):
        # Polynomial terms stored as (coefficient, ordered Gaussian coordinates).
        return [(b*prod(R[i][j] for i, j in zip(h, e)), e) for h, b in M.items()
                for e in product(range(2), repeat=len(h))]

    def moment(p):
        return normal_moment(p.count(0))*normal_moment(p.count(1))

    terms = form(T)+[(-6*scale*b, p) for b, p in form(contract(I))]
    terms.append((3*scale**2*pair(I, I), ()))
    mean = sum(b*moment(p) for b, p in terms)
    assert mean == 3*pair(S, S) != 0
    var = sum(b*c*moment(p+q) for b, p in terms for c, q in terms)-mean**2
    assert var == 24*variance(T)+72*variance(contract(S))


def check_load():
    # Two stacked bases I and I-2J/r. All squared amplitudes rational.
    for r in (4, 6, 8):
        for v in signs(r):
            m = Q(sum(v), r)
            S = [[(x+y-2*m)/r for x in v] for y in v]
            mass = sum(dot(row, row) for row in S)
            assert mass == 2*(1-m*m)
            # Output direction w=ones/sqrt(r). Input e_i or O e_i.
            assert sum(sum(row)**2/r for row in S) == mass/2
            assert sum(S[i][i]**2 for i in range(r)) == 2*mass/r
        for c in signs(r):
            # G=I-J/r. Check the squared diagonal of G diag(c) G.
            T = [[int(i == j)*x-Q(x+y, r)+Q(sum(c), r*r)
                  for i, x in enumerate(c)] for j, y in enumerate(c)]
            assert sum(T[i][i]**2 for i in range(r)) >= (
                1-Q(2, r))*sum(dot(row, row) for row in T)
    # A growing family of blocks prevents a universal multiplicative cap.
    for k in range(3, 10):
        r = 2**k
        assert Q(r+2, r*r) < Q(1, 2)*(1-Q(1, r*r))


if __name__ == "__main__":
    check_channel()
    check_load()
    for d in range(2, 10):
        half_cube(d)
    wick()
    print("Finite channel KL, sublists, antipodal matchings, reflection load and Wick variance passed")
