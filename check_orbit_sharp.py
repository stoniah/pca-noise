"""Arithmetic checks for orbit-sharp.md and orbit-cdf.md. Run without -O."""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import prod


def trace_polynomial(left, right, diagonal):
    """Laurent coefficients of the Frobenius inner product of trace forms."""
    k = sum(map(len, left))
    coeff = Counter()
    # Each matrix slot is summed against the matching slot of the other form.
    # Choose one summand of the completeness relation in each slot.
    for terms in product("dt" if diagonal else "ist", repeat=k):
        parent = list(range(4 * k))

        def root(i):
            while parent[i] != i:
                i = parent[i]
            return i

        def join(i, j):
            parent[root(i)] = root(j)

        for base, cycles in [(0, left), (2 * k, right)]:
            for cycle in cycles:
                for i, j in zip(cycle, cycle[1:] + cycle[:1]):
                    join(base + 2 * i + 1, base + 2 * j)
        for i, term in enumerate(terms):
            a, b = 2 * i, 2 * (i + k)
            if term == "d":
                join(a, a + 1)
                join(b, b + 1)
                join(a, b)
            elif term == "t":
                join(a, a + 1)
                join(b, b + 1)
            else:
                swap = int(term == "s")
                join(a, b + swap)
                join(a + 1, b + 1 - swap)
        free = len(set(map(root, range(4 * k))))
        assert 1 <= free <= 2 * k
        traces = terms.count("t")
        halves = terms.count("i") + terms.count("s")
        coeff[free - traces] += Q((-1) ** traces, 2**halves)
    return coeff


def formulas(n, diagonal):
    """Triangle norm and two symmetric 2x2 matrices in (11,12,22) order."""
    if diagonal:
        return (
            (n-1)*(n-2)/n,
            ((n-1)*3*(n*n-3*n+3)/n**2, 3*(n-1)**2/n, (n-1)*(n+1)),
            (0, 0, (n-1)*(n-2)),
        )
    f = (n-1)*(n+2)
    return (
        f*(n-2)*(n+4)/(8*n),
        (f*(n**4+5*n**3-6*n*n-36*n+72)/(16*n*n),
         f*(2*n*n+3*n-6)/(4*n), f*(n*n+n+2)/4),
        (f*n*(n+2)/16, -f*n/4, f*(n*n+n-4)/4),
    )


def certificate():
    tri = ((0, 1, 2),)
    c, cp = ((0, 2, 1, 3),), ((0, 1, 2, 3),)
    d, dp = ((0, 1), (2, 3)), ((0, 2), (1, 3))
    pairs = [(tri, tri), (c, c), (c, cp), (c, d), (c, dp), (d, d), (d, dp)]
    for diag in (False, True):
        polynomials = [trace_polynomial(a, b, diag) for a, b in pairs]
        for n in map(Q, range(4, 33)):
            norm, *grams = formulas(n, diag)
            t, cc, cx, cd, cy, dd, dx = (
                sum(v*n**j for j, v in p.items()) for p in polynomials
            )
            assert norm == t
            for scale, gram in zip((2, -1), grams):
                assert (cc+scale*cx, cd+scale*cy, dd+scale*dx) == gram
    for n in map(Q, range(4, 33)):
        tau = 8/((n+2)*(n+4))
        tri_g, *g = formulas(n, False)
        tri_b, *b = formulas(n, True)
        assert tau*tri_g == tri_b
        assert tau == 4/((n+1)*(n+2)) + 4*(n-2)/((n+1)*(n+2)*(n+4))
        assert tau < 12/((n+1)*(n+6)) < 2/(n+2)
        for i, (full, restricted) in enumerate(zip(g, b)):
            a, z, c = (tau*x-y for x, y in zip(full, restricted))
            p = n if i else n-3
            expected = (n*(n-1)*(n+2)/(2*(n+4)) if i else
                        (n-3)*(n-1)*(n*n+2*n-6)/(2*n*(n+4)))
            assert a == expected > 0
            assert a*c-z*z == p*p*(n-2)*(n-1)**2/(2*(n+4)) > 0
    print("Triangle and four-slot Gram formulas and minors passed at 29 exact points")


def pairing_counts(m):
    """Count loop-free row pairings with multiplicities, merging equivalent states."""
    @lru_cache(maxsize=None)
    def visit(counts, labels):
        if not any(counts):
            return Counter({(0, len(set(labels))): 1})
        i = next(k for k, count in enumerate(counts) if count)
        out = Counter()
        for j in range(i+1, 2*m):  # equal slots within a copy forbidden
            if counts[j] == 0:
                continue
            left = list(counts)
            left[i] -= 1
            left[j] -= 1
            a, b = sorted((labels[i % m], labels[j % m]))
            merged = tuple(a if x == b else x for x in labels)
            for (s, t), weight in visit(tuple(left), merged).items():
                out[s + int(j < m), t] += counts[j]*weight
        return out

    ans = visit((2,)*(2*m), tuple(range(m)))
    visit.cache_clear()
    return ans


def main():
    from math import comb

    certificate()
    for m in range(1, 6):
        counts = pairing_counts(m)
        total = sum((-1)**i * comb(2*m, i) * prod(range(1, 4*m-2*i, 2))
                    for i in range(2*m+1))
        assert sum(counts.values()) == total  # inclusion-exclusion on forbidden edges
        score = max(a+b for a, b in counts)
        assert score == m + m//2
        print(f"{m} doubled slots, {total} allowed pairings, maximum a+b = {score}")


def quaternion_check():
    """Independent n=4 twirl via the two SO(3) actions on quaternions."""
    import numpy as np

    def multiply(left, right):
        s, u = left[0], left[1:]
        t, v = right[0], right[1:]
        return np.r_[s*t-u@v, s*v+t*u+np.cross(u, v)]

    unit = np.eye(4)
    h = np.array([np.stack([multiply(multiply(a, x), b) for x in unit], axis=1)/2
                  for a, b in product(unit[1:], repeat=2)])
    np.testing.assert_array_equal(h, h.transpose(0, 2, 1))
    np.testing.assert_array_equal(h.trace(axis1=1, axis2=2), np.zeros(9))
    np.testing.assert_array_equal(h.reshape(9, -1) @ h.reshape(9, -1).T, np.eye(9))
    diag = np.diagonal(h, axis1=1, axis2=2)
    np.testing.assert_array_equal(diag @ diag.T, np.diag(np.eye(3).ravel()))

    def matchings(items):
        if not items:
            yield ()
        else:
            for j in range(1, len(items)):
                for tail in matchings(items[1:j]+items[j+1:]):
                    yield ((items[0], items[j]),) + tail

    for k in (2, 3):
        size = 3**k
        labels = np.indices((3,)*(2*k)).reshape(2*k, -1)
        columns = [np.all([labels[a] == labels[b] for a, b in pairs], axis=0)
                   for pairs in matchings(list(range(2*k)))]
        basis = np.stack(columns, axis=1).astype(float)
        # Orthogonal projection of all diagonal matrix units, vectorized.
        target = np.eye(size).ravel().nonzero()[0]
        avg = basis @ np.linalg.solve(basis.T @ basis, basis[target].T)
        mats = avg.T.reshape(size, size, size)
        op = sum(np.kron(mat, mat) for mat in mats)
        eigen = np.linalg.eigvalsh(op)
        assert eigen[0] > -1e-12
        if k == 2:
            np.testing.assert_allclose(eigen[-2:], [1/6, 1/3], atol=1e-12)
        else:
            np.testing.assert_allclose(eigen[-1], 1/6, atol=1e-12)
        print(f"SO(4) average on {k} slots, dimension {size**2}, top eigenvalues", eigen[-3:])


def numerical():
    """Independent check using an explicit orthonormal basis. Requires NumPy."""
    import numpy as np

    for dim in (4, 5, 6):
        basis = []
        for j in range(1, dim):
            b = np.zeros(dim)
            b[:j], b[j] = 1, -j
            basis.append(np.diag(b) / np.linalg.norm(b))
        for i in range(dim):
            for j in range(i):
                b = np.zeros((dim, dim))
                b[i, j] = b[j, i] = 1
                basis.append(b / np.sqrt(2))
        for diagonal in (False, True):
            e = np.array(basis[:dim-1] if diagonal else basis)
            inner = np.einsum("aij,bji->ab", e, e)
            np.testing.assert_allclose(inner, np.eye(len(e)), atol=1e-14)
            ab = np.einsum("aij,bjk->abik", e, e)
            triangle = np.einsum("abij,cji->abc", ab, e)
            c = np.einsum("acij,bdji->abcd", ab, ab)
            d = np.einsum("ab,cd->abcd", inner, inner)
            norm, *blocks = formulas(Q(dim), diagonal)
            np.testing.assert_allclose((triangle**2).sum(), float(norm), rtol=1e-12)
            cols = [np.array([t, t.swapaxes(1, 2), t.swapaxes(1, 3)]).reshape(3, -1)
                    for t in (c, d)]
            mat = np.vstack(cols)
            target = np.empty((6, 6))
            for i, j in product(range(2), repeat=2):
                u, v = (float(block[i+j]) for block in blocks)
                target[3*i:3*i+3, 3*j:3*j+3] = (u-v)/3 + v*np.eye(3)
            np.testing.assert_allclose(mat @ mat.T, target, atol=1e-11, rtol=1e-12)
    print("Direct triangle and 6x6 Gram arrays passed in dimensions 4, 5 and 6")
    quaternion_check()


if __name__ == "__main__":
    main()
