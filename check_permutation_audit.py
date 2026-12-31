"""Exact checks for the spectral permutation audit, using only the standard library."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial, prod


def envelope(n, t, k):
    """E[(t^2+(1-t^2)Y^2)^k] with Y a coordinate in dimension n-1."""
    t2 = t*t
    return sum(comb(k, j)*t2**(k-j)*(1-t2)**j
               * Q(prod(range(1, 2*j, 2)), prod(range(n-1, n-1+2*j, 2)))
               for j in range(k+1))


def zonals(n, t):
    z = [Q(1), t]
    for j in range(1, 63):
        z.append(((2*j+n-2)*t*z[j] - j*z[j-1])/(j+n-2))
    return z


def gap():
    assert 1-5*envelope(3, Q(7, 10), 32) > Q(1, 4)
    a, b, c = (envelope(10, Q(i, 100), 2) for i in (1, 34, 67))
    assert 1-2*a-b-2*c > Q(1, 3)
    values = []
    for n in range(3, 10):
        a, b, c = (zonals(n, Q(i, 3)) for i in range(3))
        for j in range(4, 64, 2):
            values.append((1+2*a[j]-b[j]-2*c[j], n, j))
    assert min(values) == (Q(35, 162), 3, 6)
    assert min(values)[0]-5*3*62*Q(1, 100000) > Q(1, 5)
    print("Zonal gap at the limiting triple:", len(values), "cases, minimum", min(values))


def witnesses():
    for pattern, count in [((3, 3), 2), ((2, 2, 2), 24), ((2, 2, 3), 28),
                           ((2, 2, 4), 12)]:
        counts = Counter()
        for word in product(range(len(pattern)), repeat=sum(pattern)):
            if tuple(word.count(k) for k in range(len(pattern))) != pattern:
                continue
            edges = [tuple(sorted(e)) for e in zip(word, word[1:] + word[:1])]
            if all(a != b for a, b in edges):
                counts[tuple(sorted(Counter(edges).values()))] += 1
        expect = {(3, 3): (6,), (2, 2, 2): (2, 2, 2),
                  (2, 2, 3): (1, 3, 3), (2, 2, 4): (4, 4)}
        assert counts == {expect[pattern]: count}
    for size, power, expect in [(2, 3, {(3,): 1}), (3, 3, {(1, 1, 1): 6}),
                                (4, 4, {(2, 2): 18, (1, 1, 1, 1): 72})]:
        counts = Counter()
        for edges in product(combinations(range(size), 2), repeat=power):
            degrees = Counter(x for edge in edges for x in edge)
            if all(degrees[i] == 2*power//size for i in range(size)):
                counts[tuple(sorted(Counter(edges).values()))] += 1
        assert counts == expect
    # Distinguish the two different length-eight tests. At the pole of
    # degree eight the ratio persists even for disconnected cycles.
    for lengths, expected in [((8,), (2, 12, 56, 0)), ((3, 5), (0, 0, 60, 0)),
                              ((4, 4), (4, 24, 48, 24)), ((2, 6), (4, 24, 72, 0)),
                              ((2, 2, 2, 2), (16, 96, 192, 288))]:
        pairs = []
        start = 0
        for length in lengths:
            pairs.extend((start+j, start+(j+1) % length) for j in range(length))
            start += length
        counts = []
        for pattern in ((4, 4), (2, 2, 4), (2, 3, 3), (2, 2, 2, 2)):
            labels = [i for i, k in enumerate(pattern) for _ in range(k)]
            count = 0
            for w in set(permutations(labels)):
                if any(w[i] == w[j] for i, j in pairs):
                    continue
                if len(pattern) == 4:
                    graph = {tuple(sorted((w[i], w[j]))) for i, j in pairs}
                    if len(graph) != 2:
                        continue
                count += 1
            counts.append(count)
        assert tuple(counts) == expected
    print("All cyclic walks and ordered edge products agree.")


def ninth_trace():
    # Project each ninth trace word by counting coordinate contractions.
    # An external singleton integrates out with 1/n. Two surplus legs
    # at a quartic slot permit exactly one trace, with weight 1/(n+8).
    for pattern, expected in [((4, 4), (18, 18, 0)), ((2, 2, 4), (108, 108, 540))]:
        counts = Counter()
        for extra in range(len(pattern)+1):
            labels = [i for i, k in enumerate(pattern) for _ in range(k)]+[extra]
            for w in set(permutations(labels)):
                edges = [(i, j) for i, j in zip(w, w[1:]+w[:1]) if i != j]
                deg = Counter(i for e in edges for i in e)
                if any(deg[j] < 2*k for j, k in enumerate(pattern)):
                    continue
                if len(edges) == 8:
                    counts[0] += 1
                    continue
                neighbors = [i+j-extra for i, j in edges if extra in (i, j)]
                # Pairing two copies of the pole loses the top degree there.
                choices = sum(i != j for i, j in combinations(neighbors, 2))
                counts[1 if extra == len(pattern) else 2] += choices
        assert tuple(counts[j] for j in range(3)) == expected
    print("Ninth trace separates the exact pair and triple coefficients.")


# Formal polynomial in the sums S_j of jth powers in ambient coordinates.
# Each monomial key is a sorted tuple of indices j. S_0 is m, S_1 vanishes
# in the centered model. No other low-dimensional relations are assumed.
def add(*terms):
    out = Counter()
    for c, poly in terms:
        for key, coeff in poly.items():
            out[key] += c*coeff
    return {k: v for k, v in out.items() if v}


def multiply(a, b):
    out = Counter()
    for x, u in a.items():
        for y, v in b.items():
            out[tuple(sorted(x+y))] += u*v
    return dict(out)


def tensor_checks(n, delta):
    m = n+delta
    r, h = Q(n, m), Q(delta, m)
    radius = {(2,): 1}

    def laplace(poly):
        out = Counter()

        def put(key, value):
            if delta and 1 in key:
                return
            out[tuple(sorted(j for j in key if j))] += value*m**key.count(0)

        for key, val in poly.items():
            for i, a in enumerate(key):
                if a >= 2:
                    put(key[:i]+key[i+1:]+(a-2,), val*a*(a-1)*r)
                for j in range(i):
                    b = key[j]
                    rest = key[:j]+key[j+1:i]+key[i+1:]
                    put(rest+(a+b-2,), 2*val*a*b)
                    put(rest+(a-1, b-1), -2*val*a*b*h)
        return add((1, out))

    def harmonic(poly, degree):
        out = poly
        factor, power = Q(1), {(): 1}
        for j in range(1, degree//2+1):
            poly = laplace(poly)
            power = multiply(power, radius)
            factor /= -2*j*(n+2*degree-2*j-2)
            out = add((1, out), (factor, multiply(power, poly)))
        assert not laplace(out)
        return out

    def inner(a, b, degree):
        # E[a(g)b(g)]/degree! for standard Gaussian g on the intrinsic space.
        poly = multiply(a, b)
        for _ in range(degree):
            poly = laplace(poly)
        assert not set(poly)-{()}
        return Q(poly.get((), 0), 2**degree*factorial(degree)**2)

    f = harmonic({(4,): 1}, 4)
    f2 = multiply(f, f)
    k = harmonic(add((1, {(6,): 1}), (-h, {(3, 3): 1})), 6)
    # Delta(F^2)/32 contracts one index of the two tensors.
    assert harmonic(add((Q(1, 32), laplace(f2))), 6) == k
    b = harmonic(f2, 8)
    assert harmonic({(4, 4): 1}, 8) == b
    ell = inner(f, f, 4)
    assert ell == (m-1)*(r*r-h*h-2*r/(n+2))**2 + (n*(n+1)//2-m)*(2*r/(n+2))**2
    k2, b2 = inner(k, k, 6), inner(b, b, 8)
    assert k2 >= 0 and b2 >= 0
    naive = harmonic({(6,): 1}, 6)

    # For A = harmonic(S_6), evaluate tr(F A A) using the sum of
    # squared norms of second directional derivatives along row axes.
    def direction(poly):
        out = Counter()
        for (power, key), value in poly.items():
            if power:
                out[power-1, key] += value*power*r
            for i, a in enumerate(key):
                rest = key[:i]+key[i+1:]
                out[power+a-1, rest] += value*a
                if h and a > 2:
                    out[power, tuple(sorted(rest+(a-1,)))] -= value*a*h
        return out

    deriv = direction(direction({(0, key): val for key, val in naive.items()}))
    total = Counter()
    for (i, x), u in deriv.items():
        for (j, y), v in deriv.items():
            if delta and i+j == 1:
                continue
            key = x+y+((i+j,) if i+j else ())
            total[tuple(sorted(key))] += u*v*(1 if i+j else m)
    contraction = inner(total, {(): 1}, 4)/900-2*r*inner(naive, naive, 6)/(n+2)
    if delta and n >= 5:
        assert k2*inner(naive, naive, 6) > inner(naive, k, 6)**2
    if n == 3:
        assert contraction == (Q(-6, 605), Q(3, 605))[delta]
    if n >= 10000:
        assert abs(contraction/n-1) < Q(1, 100)
        assert abs(k2/n-1) < Q(1, 100)
        assert abs(35*b2/n**2-1) < Q(1, 100)
    return k2, b2, contraction


def null_probes():
    # Integrate whole traces on three columns against products of pure
    # harmonics (z_i . u_i)^l_i. Complex z_i have zero square and all
    # mutual products one. Their Gram matrix is realizable for n >= 3.
    from functools import lru_cache

    xy = ((0, 1), (0, 2), (1, 2))
    one = {(): 1}
    edges = [{(e,): 1} for e in xy]
    s = add(*[(1, multiply(e, e)) for e in edges])
    t = multiply(multiply(edges[0], edges[1]), edges[2])
    # Traces from the characteristic polynomial of C-I.
    traces = [{(): 3}, {}, add((2, s))]
    for j in range(3, 10):
        traces.append(add((1, multiply(s, traces[-2])),
                          (2, multiply(t, traces[-3]))))
    z = [add(*[(comb(j, k), traces[k]) for k in range(1, j+1)])
         for j in range(10)]
    s3 = multiply(s, multiply(s, s))
    s4 = multiply(s, s3)
    z35 = multiply(z[3], z[5])

    @lru_cache(None)
    def pair(legs):
        if not legs:
            return {(): 1}
        out = Counter()
        i = legs[0]
        for j, count in Counter(legs[1:]).items():
            if i == j and i >= 3:
                continue
            rest = list(legs[1:])
            rest.remove(j)
            edge = ((i, j),) if i != j and i < 3 else ()
            for pattern, weight in pair(tuple(rest)).items():
                out[tuple(sorted(pattern+edge))] += count*weight
        return out

    def integrate(poly, degrees, n):
        probes = tuple((i, i+3) for i, d in enumerate(degrees) for _ in range(d))
        work = {tuple(sorted(key+probes)): u for key, u in poly.items()}
        for i in range(3):
            new = Counter()
            for key, value in work.items():
                legs = tuple(b for a, b in key if a == i)
                rest = tuple(edge for edge in key if edge[0] != i)
                if len(legs) % 2:
                    continue
                scale = value/Q(prod(range(n, n+len(legs), 2)))
                for pattern, count in pair(legs).items():
                    new[tuple(sorted(rest+pattern))] += scale*count
            work = new
        assert not set(work)-{()}
        return work.get((), 0)

    comparisons = 0
    for n in (3, 5, 11, 64):
        for degrees, tests in [
                ((6, 6, 0), [(z[6], 2), (s3, 1)]),
                ((4, 4, 4), [(z[6], 24), (s3, 6)]),
                ((4, 4, 6), [(z[7], 28)]),
                ((4, 4, 8), [(s4, 6), (z[8], 12), (z35, 0), (z[9], 108+Q(540, n+8))]),
                ((4, 6, 6), [(s4, 12), (z[8], 56), (z35, 60)]),
                ((8, 8, 0), [(s4, 1), (z[8], 2), (z35, 0), (z[9], 18+Q(18, n))])]:
            # On the unique graph use the exact radial moments per slot.
            normal = prod(Q(factorial(d), prod(range(n, n+2*d, 2))) for d in degrees)
            for poly, target in tests:
                ratio = integrate(poly, degrees, n)/normal
                assert ratio == target, (n, degrees, ratio, target)
                comparisons += 1
    print("Exact three-column integrations via null vectors:", comparisons)


if __name__ == "__main__":
    gap()
    witnesses()
    ninth_trace()
    null_probes()
    for d in (0, 1):
        for dim in [3, 4, 5, 6, 8, 11, 20, 100, 10000, 10**6]:
            norms = tensor_checks(dim, d)
            if dim == 3:
                print("n=3, ambient excess", d,
                      "sixth and eighth squared norms, 466 contraction", norms)
    print("20 rational harmonic projections and tensor norms agree.")
