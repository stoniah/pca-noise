"""Finite exact checks for edge-sign-audit.md, using rational arithmetic."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product

from check_edge_signs import moment


@lru_cache(None)
def centered(n, *indices):
    if not indices:
        return Q(1)
    i, *rest = indices
    # Expand only the first centered variable at each recursion step.
    return raw_mixed(n, (i,), tuple(rest)) - centered(n, *rest)/n


@lru_cache(None)
def raw_mixed(n, plain, rest):
    if not rest:
        return moment(n, Q(1, 2), tuple(sorted(plain)))
    return (raw_mixed(n, plain + rest[:1], rest[1:])
            - raw_mixed(n, plain, rest[1:])/n)


def kernel_variances(n):
    v = Q(2, n*(n+2))
    t = Q(4, n+4)
    fourth = n*centered(n, 0, 0, 0, 0)+n*(n-1)*centered(n, 0, 0, 1, 1)
    path = v*v*(fourth-(n-1)*v*v-t*t*(1-Q(2, n))*(n-1)*v)
    star = v**4*((n-1)**4+(n-1))/n**3
    return star, path


def verify_path(n):
    star, path = kernel_variances(n)
    v = Q(2, n*(n+2))
    t = Q(4, n+4)
    # Each entry is (coefficient, central-column indices, first and second leaves).
    terms = [(Q(1), (a, b), a, b) for a, b in product(range(n), repeat=2)]
    terms += [(-v, (), a, a) for a in range(n)]
    terms += [(-t, (a,), a, a) for a in range(n)]
    total = sum(c*d*centered(n, *(w+z))*centered(n, i, k)*centered(n, j, l)
                for c, w, i, j in terms for d, z, k, l in terms)
    assert total == path
    assert star == sum(centered(n, i, j)**4 for i, j in product(range(n), repeat=2))
    for a in range(n):
        # The mean and quadratic projections at the central column must vanish
        # on zero-sum leaf vectors. Test a spanning family of leaf contrasts.
        for b in range(1, n):
            for e in range(1, n):
                for contrast in ((), (a,)):
                    assert not sum(c*centered(n, *(w+contrast))*
                                   ((i == b)-(i == 0))*((j == e)-(j == 0))
                                   for c, w, i, j in terms)


def walks(p):
    # Coefficient in tr C^4 for a cyclic monomial and a hub of degree four.
    full = []
    for row in product(range(p), repeat=4):
        edges = sorted(tuple(sorted(ab)) for ab in zip(row, row[1:]+row[:1]))
        if all(i != j for i, j in edges):
            full.append(edges)
    path = [(0, 1), (0, 1), (0, 2), (0, 2)]
    assert full.count(path) == 4 == 2*2  # both leaf orders in the score
    assert full.count([(0, 1), (0, 3), (1, 2), (2, 3)]) == 8
    for r, k, graph, multiplicity in (
        (1, 4, ((0, 0), (0, 1), (0, 2), (0, 3)), 24),
        (2, 3, ((0, 0), (0, 1), (1, 0), (1, 2)), 2),
    ):
        assert sum(sorted((a[i], b[j]) for i, j in graph) == list(graph)
                   for a in permutations(range(r)) for b in permutations(range(k))) == multiplicity


def exact_score(n, p):
    # Marginal on the ordered roots. Test the divergence in the moving frame
    # with a polynomial velocity q_i=h(1-((y_i-y_1)/eta)^2).
    k = min(n, p)
    y = [Q(4)-Q(i, 2*k) for i in range(k)]
    eta, h = Q(2), Q(1, n)
    nu = Q(abs(n-p)-1, 2)
    q = [h*(1-((a-y[0])/eta)**2) for a in y]
    # Direct ratio at the moved roots: derivative at zero via dual numbers.
    # Square the density to handle half-integer exponents. The exponential
    # part has known log derivative and is left out of this comparison.
    def mul(a, b):
        return a[0]*b[0], a[0]*b[1]+a[1]*b[0]

    def power(x, dx, m):
        return x**m, m*dx*x**(m-1)

    ans = (Q(1), Q(0))
    for i, a in enumerate(y):
        ans = mul(ans, power(a, q[i], int(2*nu)))
        for j in range(i):
            ans = mul(ans, power(a-y[j], q[i]-q[j], 2))
    # Leibniz expansion of the full Jacobian derivative, including the first column.
    jac = [[-2*h*(a-y[0])*((j == i)-(j == 0))/eta**2
            for j in range(k)] for i, a in enumerate(y)]
    det = Q(0)
    for perm in permutations(range(k)):
        term = (Q(1), Q(0))
        for i, j in enumerate(perm):
            term = mul(term, (int(i == j), jac[i][j]))
        inv = sum(u > v for i, u in enumerate(perm) for v in perm[i+1:])
        det += (-1)**inv*term[1]
    measured = det + ans[1]/(2*ans[0])-Q(n, 2)*sum(q)
    potential = sum(u*(nu/a-Q(n, 2)) for u, a in zip(q, y))
    terms = -2*h*sum(a-y[0] for a in y)/eta**2
    terms -= h*sum(a+b-2*y[0] for i, a in enumerate(y) for b in y[:i])/eta**2
    assert measured == potential+terms
    assert all(sum(row) == 0 for row in jac)
    # Translation leaves the two relative terms unchanged, unlike a fixed center.
    assert -h*(2*k+k*(k-1))/eta**2 != 0


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    for n in range(3, 10):
        verify_path(n)
    for p in range(4, 9):
        walks(p)
    for n, p in product(range(3, 8), repeat=2):
        exact_score(n, p)
    print("7 exact star/path variances and central projections, 5 walk counts, 25 scores")
