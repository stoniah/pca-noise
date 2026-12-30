"""Independent finite checks for trace-generator.md and edge-sixth.md."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, perm, prod

from check_edge_permutation import CASES, columns, dot, orbit
from sixth_score import invariants, triangle_multiplier, weights


def beta(n, p):
    return (15+F(15, n+8)+F(36*(p-2), n)+F(24*(p-2), n*(n+2))
            + F(15*(p-2)*(p-3), n*n))


def trace_poly(n, p, k):
    """E tr C^k conditional on the first two columns, as a polynomial in their cosine."""
    @lru_cache(None)
    def integrate(edges):
        label = max((i for e in edges for i in e), default=0)
        if label <= 1:
            return {len(edges): F(1)}
        leaves = [i for e in edges if label in e for i in e if i != label]
        rest = [e for e in edges if label not in e]
        assert len(leaves) % 2 == 0
        out = {}
        # Return one pair to the graph and recurse on the remaining
        # incidences of this label (including multiplicities).
        for j in range(1, len(leaves)):
            a = leaves[0]
            b = leaves[j]
            new = rest + [(x, label) for i, x in enumerate(leaves) if i not in (0, j)]
            if a != b:
                new.append(tuple(sorted((a, b))))
            for t, v in integrate(tuple(sorted(new))).items():
                out[t] = out.get(t, 0) + v/(n+len(leaves)-2)
        return out

    ans = [F(0)]*(k+1)
    for w in product(range(p), repeat=k):
        edges = tuple(sorted(tuple(sorted((i, j))) for i, j in zip(w, w[1:]+w[:1]) if i != j))
        for t, v in integrate(edges).items():
            ans[t] += v
    return ans


def fresh(poly, n):
    m = F(1)
    val = poly[0]
    for j in range(2, len(poly), 2):
        m *= F(j-1, n+j-2)
        val += m*poly[j]
    return val


def contractions(x, n, m):
    v = dot(x, x)
    return invariants(n, m, F(sum(t**3 for t in x)**2, v**3),
                      F(sum(t**4 for t in x), v*v), F(sum(t**6 for t in x), v**3), F(1))


def projected(cols, centered):
    m = len(cols[0])
    n = m-int(centered)
    w = weights(m, centered)
    params = [contractions(x, n, m) for x in cols]
    pair = sum(2*(w[0]*a*c+w[1]*(a*d+b*c)+w[2]*b*d)
               for (_, a, b), (_, c, d) in combinations(params, 2))
    triple = sum(x[0]*y[0]*z[0] for x, y, z in combinations(params, 3))
    return pair, triangle_multiplier(n, m, F(1))*triple


def orbit_three(m, centered):
    n = m-int(centered)
    cols = columns(m, centered)
    a, b, c = cols
    l, r, s = [dot(x, x) for x in cols]
    q = l*r*s
    total4 = total6 = count = 0
    cs = list(orbit(c, centered))
    for j in orbit(b, centered):
        for k in cs:
            x, y, z = dot(a, j), dot(a, k), dot(j, k)
            t = x*x*s+y*y*r+z*z*l
            h = 2*x*y*z
            # Recursion from the characteristic polynomial of C-I.
            u = [3, 0, 2*t*q]
            for i in range(3, 7):
                u.append(t*q*u[i-2]+h*q*q*u[i-3])
            total4 += sum(comb(4, i)*u[i]*q**(4-i) for i in range(5))
            total6 += sum(comb(6, i)*u[i]*q**(6-i) for i in range(7))
            count += 1
    d4 = F(total4, count*q**4)-fresh(trace_poly(n, 3, 4), n)
    d6 = F(total6, count*q**6)-fresh(trace_poly(n, 3, 6), n)
    assert d6-beta(n, 3)*d4 == sum(projected(cols, centered))
    return count


def orbit_two(m, centered):
    n = m-int(centered)
    a = tuple(3*i*i-2*i-4 for i in range(m))
    b = tuple((5*i+2) % 9 for i in range(m))
    if centered:
        a, b = [tuple(m*t-sum(y) for t in y) for y in (a, b)]
    norm = dot(a, a)*dot(b, b)
    s = t = count = 0
    for v in orbit(b, centered):
        r = dot(a, v)**2
        s += r**3
        t += r**2
        count += 1
    v = F(s, norm**3*count)-F(15*t, (n+8)*norm**2*count)
    v += F(45, n*(n+8)*(n+6))-F(15, (n+8)*(n+6)*(n+4))
    assert projected((a, b), centered) == (2*v, 0)
    return count


def add(a, b, c=1):
    return [x+c*y for x, y in zip(a, b)]


def chebyshev_check(r):
    # Independent moments from Narayana numbers, no diffusion recurrence.
    g = r*r
    mu = [1]+[sum(F(comb(k, i)*comb(k, i-1), k)*g**i for i in range(1, k+1))
              for k in range(1, 13)]
    polys = [[2]+[0]*6, [-1-g, 1]+[0]*5]
    for _ in range(2, 7):
        polys.append(add(add([0]+polys[-1][:-1], polys[-1], -1-g), polys[-2], -g))
    edge = (1+r)**2
    for j in range(2, 7):
        drift = [F(0)]*7
        a = polys[j]
        for k in range(2, 7):
            v = a[k]*k
            drift[k] += v
            drift[k-1] -= g*v
            for i in range(1, k):
                drift[i] -= v*mu[k-1-i]
                drift[k-1-i] -= v*mu[i]
        assert drift[2:] == [j*x for x in a[2:]]
        assert sum(k*a[k]*(edge**k-edge*mu[k]/g) for k in range(1, 7)) == j*j*edge*r**(j-1)
        for l in range(2, 7):
            energy = sum(2*i*k*a[i]*polys[l][k]*(mu[i+k-1]-mu[i]*mu[k]/g)
                         for i, k in product(range(1, 7), repeat=2))
            assert energy == (j == l)*2*j*j*g**j


def cycle_count(shape):
    # All relabelings and endpoint swaps at the six vertices are possible.
    # Enumerate relabelings first, then count the bijections of parallel edges.
    from itertools import permutations
    adj = []
    offset = 0
    for l in shape:
        adj.extend((offset+i, offset+(i+1) % l) for i in range(l))
        offset += l

    def graph(p):
        return sorted(tuple(sorted((p[i], p[j]))) for i, j in adj)

    base = graph(range(offset))
    valid = sum(graph(p) == base for p in permutations(range(offset)))
    return valid*2**shape.count(2)


def score_gram(m, centered):
    """Direct sphere moments from projected Gaussian coordinates, through degree 12."""
    n = m-int(centered)

    @lru_cache(None)
    def wick(shape):
        if not shape:
            return F(1)
        result = F(0)
        for i, count in enumerate(shape):
            choices = count - (i == 0)
            if choices:
                rest = list(shape)
                rest[0] -= 1
                rest[i] -= 1
                cov = (i == 0)-F(m-n, m)
                result += choices*cov*wick(tuple(sorted(filter(None, rest))))
        return result

    def moment(powers):
        # Sum over equality patterns of the power sums' coordinate labels.
        def rec(shape, tail):
            if not tail:
                return perm(m, len(shape))*wick(tuple(sorted(shape)))
            total = rec(shape+tail[:1], tail[1:])
            for i, s in enumerate(shape):
                total += rec(shape[:i]+(s+tail[0],)+shape[i+1:], tail[1:])
            return total
        return rec((), powers)/prod(range(n, n+sum(powers), 2))

    # Affine coefficients in 1, p4, p6, p3^2 obtained by interpolation.
    rows = [invariants(n, m, F(c), F(a), F(b), F(1))
            for a, b, c in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]]
    h, a, b = [tuple([v[0]] + [x-v[0] for x in v[1:]]) for v in zip(*rows)]
    powers = [(), (4,), (6,), (3, 3)]
    gram = [[moment(i+j) for i in powers] for j in powers]

    def inner(x, y):
        return dot(x, [dot(r, y) for r in gram])

    for v in (h, a, b):
        assert dot(gram[0], v) == 0
    assert inner(h, a) == inner(h, b) == 0
    aa, ab, bb = weights(m, centered)
    s, t, u = inner(a, a), inner(a, b), inner(b, b)
    trace = aa*s+2*ab*t+bb*u
    determinant = (aa*bb-ab*ab)*(s*u-t*t)
    rank = 1+int(centered and m >= 6)
    eigen = F(720, prod(range(n, n+12, 2)))
    assert trace == rank*eigen
    assert trace**2-2*determinant == rank*eigen**2
    h2 = F(24*(n-1), (n+2)**2*(n+4)*(n+6))
    assert inner(h, h) == h2*(F(n-2, n+1) if centered else 1)


def exact():
    for n, centered in product((3, 4, 5, 6, 8, 24, 127, 1000), (False, True)):
        score_gram(n+int(centered), centered)
    print("Fourth and sixth score Gram matrices: 16 rational projected-Gaussian checks")
    for value in (F(1, 5), F(1, 2), F(1), F(3, 2), F(7)):
        chebyshev_check(value)
    assert [cycle_count(s) for s in [(6,), (4, 2), (3, 3), (2, 2, 2)]] == [12, 32, 72, 384]
    for n, p in ((3, 2), (3, 3), (5, 4), (7, 5), (4, 6)):
        c = trace_poly(n, p, 6)
        assert not any(c[1::2]) and c[6] == 2
        assert c[4]+c[6]*F(15, n+8) == 2*beta(n, p)
    three = sum(orbit_three(*shape) for shape in CASES)
    two = sum(orbit_two(m, centered) for m, centered in
              [(4, False), (5, False), (5, True), (6, True), (7, True)])
    print(f"Sixth edge: 5 aspect ratios, 4 cycle counts, {three} triple and {two} pair randomizations")


def numerical():
    import numpy as np
    from sixth_score import components, residual_shift

    rng = np.random.default_rng(12801)
    # Check the two-extra-label coefficient against all four-column
    # relative randomizations. Use ordinary matrix powers for both traces.
    cases = 0
    for m, centered in [(3, False), (4, True)]:
        x = rng.normal(size=(m, 4))
        if centered:
            x -= x.mean(axis=0)
        x /= np.linalg.norm(x, axis=0)
        second, third, fourth = [np.array(list(orbit(u, centered))) for u in x.T[1:]]
        i, j = np.indices((len(third), len(fourth))).reshape(2, -1)
        batch = np.empty((len(i), m, 4))
        batch[:, :, 0] = x[:, 0]
        batch[:, :, 2] = third[i]
        batch[:, :, 3] = fourth[j]
        sums = np.zeros(2)
        for u in second:
            batch[:, :, 1] = u
            c = batch.transpose(0, 2, 1) @ batch
            for idx, power in enumerate((4, 6)):
                sums[idx] += np.linalg.matrix_power(c, power).trace(axis1=1, axis2=2).sum()
        count = len(second)*len(i)
        cases += count
        n = m-int(centered)
        fourth_mean, sixth_mean = [float(fresh(trace_poly(n, 4, k), n)) for k in (4, 6)]
        change = sums[1]/count-sixth_mean-float(beta(n, 4))*(sums[0]/count-fourth_mean)
        np.testing.assert_allclose(change, sum(components(x, centered=centered)), atol=3e-11, rtol=0)
    print(f"Sixth trace checked on {cases} relative four-column randomizations")
    for m, centered in CASES + [(6, True), (8, True), (14, False), (127, True)]:
        cols = rng.integers(-7, 9, (5, m))
        exact_cols = [[int(v) for v in x] for x in cols]
        if centered:
            exact_cols = [[v*m-sum(x) for v in x] for x in exact_cols]
        ref = list(map(float, projected(exact_cols, centered)))
        x = cols.T
        y = np.stack((x, x*np.array([-1e25, 2e11, -1e-22, 1., 5.])))
        obs = components(y, centered=centered)
        for a, b in zip(obs, ref):
            np.testing.assert_allclose(a, b, rtol=2e-9, atol=1e-21)
        n = m-int(centered)
        g = 5/n
        np.testing.assert_allclose(residual_shift(y, centered=centered),
                                   sum(ref)*(1+g**0.5)**2/(n*g**3.5), rtol=1e-8, atol=1e-20)
    for bad in [np.ones((4, 3)), np.zeros((4, 3)), np.array([4.]),
                np.full((4, 4), np.nan), np.eye(7, dtype=complex)]:
        try:
            components(bad)
        except ValueError:
            continue
        raise AssertionError("invalid input accepted")

    # Differentiate by rotations in ambient coordinate planes. Fourier
    # differentiation is exact for these trigonometric polynomials up to roundoff.
    for n, p in [(3, 4), (5, 3), (7, 7)]:
        x = rng.normal(size=(n, p))
        x /= np.linalg.norm(x, axis=0)
        c = x.T @ x
        t = [n] + [np.trace(np.linalg.matrix_power(c, j)) for j in range(1, 7)]
        d = [None] + [np.diag(np.linalg.matrix_power(c, j)) for j in range(1, 7)]
        freq = np.fft.fftfreq(32, 1/32)
        theta = 2*np.pi*np.arange(32)/32
        grad = []
        lap = np.zeros(7)
        for i in range(p):
            for a, b in combinations(range(n), 2):
                z = np.broadcast_to(x, (32, n, p)).copy()
                z[:, a, i] = np.cos(theta)*x[a, i]-np.sin(theta)*x[b, i]
                z[:, b, i] = np.sin(theta)*x[a, i]+np.cos(theta)*x[b, i]
                eig = np.linalg.eigvalsh(z.transpose(0, 2, 1) @ z)
                fourier = np.fft.fft(np.array([(eig**j).sum(1) for j in range(7)]), axis=1)/32
                grad.append((fourier @ (1j*freq)).real)
                lap += (fourier @ (-freq**2)).real
        grad = np.array(grad)
        for j in range(2, 7):
            drift = t[j]-p*t[j-1]/n-sum(
                t[i]*t[j-i-1]+t[j-1]-2*d[i]@d[j-i] for i in range(1, j))/n
            np.testing.assert_allclose(-lap[j]/(2*n), j*drift, rtol=2e-9, atol=1e-9)
            for k in range(2, 7):
                energy = 2*j*k*(np.linalg.matrix_power(c, j+k-1).trace()-d[j]@d[k])/n
                np.testing.assert_allclose(grad[:, j]@grad[:, k]/(2*n), energy,
                                           rtol=2e-9, atol=1e-9)
    print("Sixth score batches and 90 spectral generator identities checked")


if __name__ == "__main__":
    exact()
