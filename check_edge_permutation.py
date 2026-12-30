"""Exact permutation and three-column identities. See edge-permutation.md."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, prod

from check_edge_triangle import cosine


def zonal(n, ell):
    # Monic polynomial from the spherical eigenvalue equation, normalized at 1.
    terms = {ell: F(1)}
    for k in range(ell-2, -1, -2):
        terms[k] = -terms[k+2]*(k+2)*(k+1)/((ell-k)*(ell+k+n-2))
    return {k: a/sum(terms.values()) for k, a in terms.items()}


def projected_energy(n, ell):
    """Mixed velocity inner product, integrated via the addition formula."""
    val = F(0)
    for k, a in zonal(n, ell).items():
        if k >= 2:
            val -= a*k*(k-1)*(cosine(n, k-2)-3*cosine(n, k)+2*cosine(n, k+2))
        val += a*k*(cosine(n, k)-n*cosine(n, k+2))
    return val*F(n, n+2)


def check_flow():
    """Twice differentiate a zonal harmonic, then integrate two spheres exactly.

    Lower-case letters stand for scalar cosines a,b,c with a fixed axis
    and x,y,z within the triple. Work with D/n, using unscaled cosines.
    """
    edges = dict(zip("abcxyz", ("au", "av", "aw", "uv", "uw", "vw")))
    names = {tuple(sorted(ab)): letter for letter, ab in edges.items()}
    # Each entry gives the positive and negative monomials of a derivative.
    field = dict(zip("abcxyz", (("zyb", "zxc"), ("yxc", "yza"), ("xza", "xyb"),
                                ("xyy", "xzz"), ("yzz", "yxx"), ("zxx", "zyy"))))

    def diff(poly):
        ans = {}
        for word, value in poly.items():
            for j, symbol in enumerate(word):
                for sign, term in zip((1, -1), field[symbol]):
                    key = "".join(sorted(word[:j]+term+word[j+1:]))
                    ans[key] = ans.get(key, 0)+sign*value
        return {key: v for key, v in ans.items() if v}

    @lru_cache(None)
    def integrate(word, slots, n, t):
        if not slots:
            return t**len(word)
        i = slots[0]
        neighbors = [edges[s].replace(i, "") for s in word if i in edges[s]]
        if len(neighbors) % 2:
            return F(0)
        if not neighbors:
            return integrate(word, slots[1:], n, t)
        # Pair the first occurrence with each of the others. Multiply by
        # the new inner product, equal to one for repeated neighbors.
        total = F(0)
        src = neighbors[0]
        for dst in neighbors[1:]:
            rest = list(word)
            for vertex in (src, dst):
                rest.remove(names[tuple(sorted((i, vertex)))])
            if src != dst:
                rest.append(names[tuple(sorted((src, dst)))])
            total += integrate("".join(sorted(rest)), slots, n, t)
        return total/(n+len(neighbors)-2)

    checked = 0
    for n, ell in product((3, 5, 16, 103), (4, 6, 8)):
        poly = {"a"*k: c for k, c in zonal(n, ell).items()}
        second = diff(diff(poly))
        for t in (F(0), F(3, 5), F(1)):
            for slots in ("vw", "wu", "vu"):
                ans = n*n*sum(c*integrate(word, slots, n, t)
                              for word, c in second.items())
                own = sum(c*t**len(word) for word, c in poly.items())
                assert ans == (-2*ell*(ell+n-2)*own/(n+2) if slots == "vw" else 0)
                checked += 1
    print(f"Frame field: {checked} exact one-column second derivatives")


def columns(m, centered):
    raw = [(2, 0, 5, -2, 6), (-1, 4, 3, 5, -5), (7, -4, 2, 2, 0)]
    cols = [a[:m] for a in raw]
    if centered:
        return [tuple(m*t-sum(a) for t in a) for a in cols]
    return cols


def dot(a, b):
    return sum(i*j for i, j in zip(a, b))


def orbit(a, centered):
    for x in permutations(a):
        if centered:
            yield x
        else:
            for signs in product((-1, 1), repeat=len(x)):
                yield tuple(i*j for i, j in zip(signs, x))


def trace_change(m, centered):
    """Average all relative permutations of three columns with integer arithmetic."""
    n = m-int(centered)
    a, b, c = columns(m, centered)
    u, v, w = [dot(x, x) for x in (a, b, c)]
    denom = u*v*w
    total = count = 0
    cs = list(orbit(c, centered))
    for j in orbit(b, centered):
        x = dot(a, j)
        for k in cs:
            y, z = dot(a, k), dot(j, k)
            squares = x*x*w+y*y*v+z*z*u
            total += 12*squares*denom+24*x*y*z*denom+2*squares*squares
            count += 1
    change = (F(total, count*denom**2)-F(36, n)
              - F(36, n*n)-F(18, n*(n+2)))
    vals = [F(sum(i**4 for i in x), dot(x, x)**2)-F(3*n, m*(n+2))
            for x in (a, b, c)]
    scale = F(n+2, n*(n-1))
    if centered:
        scale *= F(n+1, n-2)
    assert change == 2*scale*sum(x*y for x, y in combinations(vals, 2))
    return change, count


CASES = [(3, False), (4, True), (5, True)]


def exact():
    check_flow()
    for n in (3, 4, 5, 6, 9, 17, 100, 100003):
        for ell in (2, 4, 6, 8, 10, 12):
            cross = projected_energy(n, ell)
            own = F(2*ell*(ell+n-2), n+2)
            assert cross == (-own/2 if ell == 2 else 0)
        # Recompute the fourth pair match using orthogonality against squares.
        f = zonal(n, 4)
        norm = sum(a*b*cosine(n, j+k) for j, a in f.items() for k, b in f.items())
        assert norm == F(1, comb(n+3, 4)-comb(n+1, 2))
        assert sum(a*cosine(n, j+4) for j, a in f.items()) == norm/f[4]
        assert norm/f[4]**2 == F(24*(n-1)*(n+1), n*(n+2)**2*(n+4)**2*(n+6))
    count = sum(trace_change(*shape)[1] for shape in CASES)
    print(f"Permutation edge: 48 velocity pairings and {count} relative randomizations")


def numerical():
    import numpy as np
    from edge_permutation import score, shift, trace4_change, dimension
    from simulate_edge_permutation import probe
    for m, centered in CASES:
        ref, _ = trace_change(m, centered)
        x = np.asarray(columns(m, centered), dtype=float).T
        np.testing.assert_allclose(trace4_change(x, centered=centered),
                                   float(ref), atol=1e-12)
        n, p = m-int(centered), 3
        gamma = p/n
        b = (1+np.sqrt(gamma))**2
        expected = 4*np.sqrt(3)*b*score(x, centered=centered)/(
            n**2*gamma**1.5*np.sqrt(dimension(n)))
        xs = np.stack((x, x*1e175, x*1e-180, x*np.array([-3.0, 2.0, 0.4])))
        if centered:
            xs[-1] += 11
        np.testing.assert_allclose(shift(xs, centered=centered), expected, atol=1e-12)
    rng = np.random.default_rng(763864)
    checked = 0
    for n, p in ((4, 4), (5, 12), (12, 6), (19, 19), (22, 14)):
        for _ in range(12):
            M = rng.standard_normal((n, p))
            M /= np.linalg.norm(M, axis=0)
            a, b, c = M[:, :3].T
            x, y, z = np.sqrt(n)*np.array([a @ b, a @ c, b @ c])
            A = np.column_stack((z*(y*b-x*c), y*(x*c-z*a), x*(z*a-y*b)))
            N = M[:, :3]
            np.testing.assert_allclose((A*N).sum(0), 0, atol=1e-12)
            np.testing.assert_allclose(A @ N.T+N @ A.T, 0, atol=1e-12)
            d = np.sqrt(n)*(A.T @ N+N.T @ A)
            np.testing.assert_allclose(d[np.triu_indices(3, 1)],
                                       [x*(y*y-z*z), y*(z*z-x*x), z*(x*x-y*y)],
                                       atol=1e-12)
            # Directional check using the left singular vector and a zonal polynomial.
            w = np.linalg.svd(M, full_matrices=False)[0][:, 0]
            r = w @ M
            grad = 2*(np.outer(w, r)-M*r**2)
            h4 = dimension(n)
            scale = n**2*(p/n)**1.5/(4*np.sqrt(3)*(1+np.sqrt(p/n))**2)

            def val(t):
                mat = M+t*grad
                mat /= np.linalg.norm(mat, axis=0)
                data = (mat.T @ mat)[np.triu_indices(p, 1)]
                poly = sum(float(coef)*data**j for j, coef in zonal(n, 4).items())
                return poly.sum()*np.sqrt(h4/comb(p, 2))*scale

            g, q, _ = probe(M)
            np.testing.assert_allclose(q, val(0), atol=1e-10)
            dt = 2e-6
            np.testing.assert_allclose(g, (val(dt)-val(-dt))/(16*(n+2)*dt),
                                       atol=1e-7, rtol=2e-7)
            # The cycle trace equality is up to a dimension-dependent constant.
            def compare(mat):
                P = mat.T @ mat
                B = np.einsum("ij,kj->jik", mat, mat)-np.eye(n)/n
                t4 = sum(np.trace(B[i] @ B[j] @ B[k] @ B[l])
                         for i, j, k, l in permutations(range(p), 4))
                r2 = np.trace(P @ P)
                t3 = np.trace(P @ P @ P)-3*(1+p/n-2/n)*r2
                off = P-np.eye(p)
                det = (np.trace(np.linalg.matrix_power(off, 4))
                       - 2*sum((off**2).sum(0)**2)+(off**4).sum()
                       - 4*(p-3)/n*t3-6*(p-2)*(p-3)/n**2*r2)
                return t4-det
            if p <= 6:
                np.testing.assert_allclose(compare(M), compare(np.eye(n, p)), atol=1e-10)
            checked += 1
    print(f"Permutation edge: {checked} frame velocities and slope checks, "
          "direct cycles, rescaling and exact trace matches")


if __name__ == "__main__":
    exact()
