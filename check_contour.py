"""An independent contour calculation of the real Wishart operators.

All coefficients are rational. Each finite series in T=h*x or h is stored
in ascending order. Airy contour polynomials are sparse dictionaries.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import factorial, prod
from random import Random


def mul(*args):
    out = args[0]
    for b in args[1:]:
        out = [sum(out[i]*b[j-i] for i in range(j+1)) for j in range(len(b))]
    return out


def power(a, exponent):
    assert a[0] == 1
    # Differentiate b = a^exponent and compare coefficients in a b' = exponent a' b.
    b = [Q(1)]
    for j in range(1, len(a)):
        b.append(sum(((exponent+1)*i-j)*a[i]*b[j-i] for i in range(1, j+1))/j)
    return b


def coordinates(tau, m):
    # Solve J^2 phi (1+T phi)=(1+tau T phi)^2, J=(T phi)'.
    phi = [Q(1)]+[Q(0)]*m
    for j in range(1, m+1):
        jac = [(i+1)*x for i, x in enumerate(phi)]
        p = [Q(1)]+phi[:-1]
        q = [Q(1)]+[tau*x for x in phi[:-1]]
        phi[j] = (mul(q, q)[j]-mul(jac, jac, phi, p)[j])/(2*j+3)
    jac = [(i+1)*x for i, x in enumerate(phi)]
    inv = power(jac, -1)
    den = power([Q(1)]+[tau*x for x in phi[:-1]], -1)
    first = [i*x for i, x in enumerate(jac) if i]+[Q(0)]
    second = [i*x for i, x in enumerate(first) if i]+[Q(0)]
    u = [-tau*tau*x/4-y/2+3*z/4 for x, y, z in
         zip(mul(jac, jac, den, den), mul(second, inv), mul(first, inv, first, inv))]
    amplitude = mul(power(jac, Q(3, 2)), den)
    ratio = mul([Q(1)]+[(2-tau)*x for x in phi[:-1]], den)
    # Reverse the coordinate series with Lagrange inversion.
    rev = [power(phi, -j-1)[j]/(j+1) for j in range(m+1)]
    return inv, u, amplitude, ratio, den, rev


def put(poly, i, v):
    if v:
        poly[i] = poly.get(i, 0)+v
        if not poly[i]:
            del poly[i]


def plus(*terms):
    out = {}
    for c, p in terms:
        for i, v in p.items():
            put(out, i, c*v)
    return out


def xpower(p, k):
    for _ in range(k):
        q = {}
        for i, a in p.items():
            put(q, i+2, a)
            put(q, i-1, i*a)
        p = q
    return p


def vector_product(u, waves, j):
    return plus(*((u[r], xpower(waves[j-r], r)) for r in range(j+1)))


def profiles(tau, m):
    inv, potential, amp, ratio, den, rev = coordinates(tau, m)
    y, f, q, scale = [], [], [], []
    for j in range(m+1):
        source = vector_product(potential, y, j-2)
        y.append({i+1: -v/(i+1) for i, v in source.items()})
        # The transformed density still has constant symbol one.
        delta = int(j == 0)-vector_product(amp, y, j).get(0, 0)
        put(y[-1], 0, Q(delta))
        f.append(vector_product(amp, y, j))
        raw = plus((1, vector_product(ratio, f, j)),
                   (tau**3/2, vector_product(den, f, j-3)))
        scale.append(raw.get(0, Q(0)))
        q.append(plus((1, raw), *((-scale[i], q[j-i]) for i in range(1, j+1))))
        assert all(i <= 2*j and (i-2*j) % 3 == 0 for poly in (f[j], q[j]) for i in poly)
    return inv, f, q, rev


def quotient(p):
    # Synthetic division by z+v, working from the highest power of v.
    result = {}
    for j in range(max((j for i, j in p), default=0), 0, -1):
        for i in [i for i, k in p if k == j]:
            coeff = p.pop((i, j))
            result[i, j-1] = coeff
            put(p, (i+1, j-1), -coeff)
    assert not p
    return result


@lru_cache(None)
def on_base(r):
    # (z M_z^r + v M_v^r) (v-z)/(v+z), M_z = z^2 + d/dz.
    data = {}
    for i, v in xpower({0: Q(1)}, r).items():
        put(data, (i+1, 1), v)
        put(data, (1, i+1), -v)
    for i, v in xpower({1: Q(1)}, r).items():
        put(data, (i+1, 0), -v)
        put(data, (0, i+1), v)
    return quotient(plus((1, data), (-r, on_base(r-1) if r else {})))


def on_poly(r, data):
    out = {}
    for (i, j), x in data.items():
        for l, b in xpower({i: x}, r).items():
            put(out, (l+1, j), b)
        for l, b in xpower({j: x}, r).items():
            put(out, (i, l+1), b)
    return out


def kernels(tau, m):
    inv, f, q, rev = profiles(tau, m)
    corrections = [None]
    for j in range(1, m+1):
        numerator = {}
        for r in range(j+1):
            for i, x in q[r].items():
                for l, y in vector_product(inv, f, j-r).items():
                    put(numerator, (i, l+1), x*y)
                    put(numerator, (l+1, i), -x*y)
        for r in range(1, j+1):
            acted = on_base(r) if r == j else on_poly(r, corrections[j-r])
            numerator = plus((1, numerator), (-inv[r], acted))
        p = quotient(numerator)
        assert all(p[l, i] == -v and i+l <= 2*j and (i+l-2*j) % 3 == 0
                   for (i, l), v in p.items())
        assert {l: x for (i, l), x in p.items() if not i} == f[j]
        corrections.append(p)
    return corrections, rev


def pf_ratio(nodes, data):
    # For odd order append 0. Both Pfaffians then have the opposite border.
    z = (*nodes, 0) if len(nodes) % 2 else tuple(nodes)
    m = len(data)-1
    entries = {}
    denominator = Q(1)
    for i, j in combinations(range(len(z)), 2):
        a, b = z[i], z[j]
        s = Q(b-a, b+a)
        denominator *= s
        entries[i, j] = [s]+[sum(c*a**i1*b**i2 for (i1, i2), c in p.items()) for p in data[1:]]

    @lru_cache(None)
    def pf(indices):
        if not indices:
            return [Q(1)]+[Q(0)]*m
        values = [Q(0)]*(m+1)
        for k in range(1, len(indices)):
            pm = (-1)**(k+1)
            sub = pf(indices[1:k]+indices[k+1:])
            term = mul(entries[indices[0], indices[k]], sub)
            values = [x+pm*y for x, y in zip(values, term)]
        return values

    result = pf(tuple(range(len(z))))
    assert result[0] == denominator
    return [v/denominator for v in result]


def odd_monomials(bound, least=1):
    yield ()
    for i in range(least, bound+1, 2):
        for rest in odd_monomials(bound-i, i):
            yield (i,)+rest


def value(indices, z):
    return prod(sum(x**k for x in z) for k in indices)


@lru_cache(None)
def interpolation(m):
    # A square full-rank substitution matrix suffices by stability and the degree bound.
    keys = list(odd_monomials(2*m))
    n = len(keys)
    rng = Random(43059)
    # Permuting the four arguments leaves an identical row.
    samples = []
    while len(samples) < n:
        row = tuple(sorted(rng.sample(range(1, 32), 4)))
        if row not in samples:
            samples.append(row)
    matrix = [[Q(value(idx, z)) for idx in keys]+[Q(i == j) for j in range(n)]
              for i, z in enumerate(samples)]
    for i in range(n):
        k = next(k for k in range(i, n) if matrix[k][i])
        matrix[i], matrix[k] = matrix[k], matrix[i]
        row = [v/matrix[i][i] for v in matrix[i]]
        for k in range(n):
            if k != i and matrix[k][i]:
                matrix[k] = [a-matrix[k][i]*b for a, b in zip(matrix[k], row)]
        matrix[i] = row
    assert all(matrix[i][j] == (i == j) for i in range(n) for j in range(n))
    return keys, samples, [row[n:] for row in matrix]


def insertions(data):
    m = len(data)-1
    keys, samples, inverse = interpolation(m)
    samples_out = [pf_ratio(z, data) for z in samples]
    ans = []
    for j in range(m+1):
        poly = {}
        for idx, row in zip(keys, inverse):
            v = sum(x*y[j] for x, y in zip(row, samples_out))
            put(poly, idx, v)
        assert all(sum(idx) <= 2*j and (sum(idx)-2*j) % 3 == 0 for idx in poly)
        assert j == 0 or () not in poly
        ans.append(poly)
    for length in (0, 1, 2, 3, 5, 6, 7):
        z = tuple(range(1, length+1))
        actual = pf_ratio(z, data)
        for poly, y in zip(ans, actual):
            assert sum(value(idx, z)*v for idx, v in poly.items()) == y
    return ans


@lru_cache(None)
def ward(indices):
    # I(P_{k+2} A) = s I(P_k A) - I(delta_k A) - 2 sum I(P_i P_{k-1-i} A)
    if not indices or indices[-1] == 1:
        return {(0, len(indices)): Q((-1)**len(indices))}
    k, rest = indices[-1]-2, indices[:-1]

    def reduce(other):
        return ward(tuple(sorted(other)))

    data = {(p+1, r): c for (p, r), c in reduce(rest+(k,)).items()}
    for i, v in enumerate(rest):
        data = plus((1, data), (-v, reduce(rest[:i]+rest[i+1:]+(v+k-1,))))
    for i in range(1, k-1, 2):
        data = plus((1, data), (-2, reduce(rest+(i, k-1-i))))
    return data


def contour(tau, m=5):
    if not 1 <= m <= 7:
        raise ValueError("Four-variable interpolation supports orders one to seven")
    tau = Q(tau)
    data, rev = kernels(tau, m)
    expanded = insertions(data)
    delta = [Q(0)]+rev[1:]
    result = [{} for _ in range(m+1)]
    for j, poly in enumerate(expanded):
        op = plus(*((v, ward(idx)) for idx, v in poly.items()))
        for (p, k), c in op.items():
            series = power(rev, p)
            for b in range(m+1-j):
                for i in range(b, m+1-j):
                    put(result[j+i], (p+b+i, k+b), c*series[i]/factorial(b))
                series = mul(series, delta)
    assert result[0] == {(0, 0): 1}
    return result[1:]


def leading(op, tau, j):
    d, c = (tau-3)/5, (1-2*tau)/5
    k = -2*(4*tau**2+26*tau-39)/175
    top = {(0, 2*j): d**j/factorial(j)}
    put(top, (2, 2*j-1), c*d**(j-1)/factorial(j-1))
    if j >= 2:
        put(top, (1, 2*j-2), k*d**(j-2)/factorial(j-2))
        put(top, (4, 2*j-2), c*c*d**(j-2)/(2*factorial(j-2)))
    assert top == {key: v for key, v in op.items() if key[1] >= max(1, 2*j-2)}
    for r in range(j+1):
        assert op.get((2*r, 2*j-r), 0) == c**r*d**(j-r)/(factorial(r)*factorial(j-r))
        assert not any(p > 2*r for p, l in op if l == 2*j-r)


def discrete_checks():
    # Compare (7) with the original bordered determinant, without taking
    # a square root or using its transformation into two skew matrices.
    from check_global import det

    tau = Q(3, 5)
    corrections, _ = kernels(tau, 2)
    _, profiles_f, _, _ = profiles(tau, 2)
    # Up to six nodes give at most three pair factors of degree two.
    data = corrections+[{}]*4
    comparisons = 0
    for n in range(1, 7):
        nodes = tuple(range(1, n+1))
        weights = {z: Q((-1)**(z+1), z+1) for z in nodes}
        reduced = []
        for j in range(n+1):
            for subset in combinations(nodes, j):
                delta = prod(Q(y-x, y+x) for x, y in combinations(subset, 2))
                scale = prod(weights[z]/(2*z) for z in subset)
                reduced.append((j, delta**2*scale, pf_ratio(subset, data)))
        for h in (Q(0), Q(1, 11), Q(-1, 9)):
            f = {x: weights[x]*sum(c*h**j*x**i
                                   for j, p in enumerate(profiles_f) for i, c in p.items())
                 for x in nodes}
            # B(x,y) = half the integral of the skew kernel in the second coordinate.
            b = {}
            for x in nodes:
                for y in nodes:
                    value = Q(y-x, y+x)+sum(c*h**j*x**i*y**k
                                             for j, p in enumerate(corrections[1:], 1)
                                             for (i, k), c in p.items())
                    b[x, y] = weights[x]*weights[y]*value/(2*y)
            for w in (Q(-2, 3), Q(1, 2), Q(1)):
                matrix = []
                for x in nodes:
                    row = [(x == z)-w*f[x]/(2*z)-w*w*sum(b[x, y]/(y+z) for y in nodes)
                           for z in nodes]
                    matrix.append(row+[-w*w*sum(b[x, y] for y in nodes)])
                bottom = [Q(1, z)-w*sum(f[y]/(y*(y+z)) for y in nodes)
                          for z in nodes]
                matrix.append([v/2 for v in bottom]+[1-w*sum(f[y]/y for y in nodes)/2])

                def branch(sign):
                    return sum((sign*w)**j*c*sum(v*h**i for i, v in enumerate(poly))
                               for j, c, poly in reduced)

                exact = det(matrix)
                assert exact == branch(-1)**2
                assert exact != branch(1)**2
                comparisons += 1
    print(comparisons, "discrete contour determinants and reversed-sign controls passed")


def top_check(tau, m):
    # Integrate the turning-point equation first, then invert by Lagrange.
    sqrt_factor = power([Q(1), Q(1)]+[Q(0)]*(m-1), Q(1, 2))
    integrand = mul(sqrt_factor, [(-tau)**j for j in range(m+1)])
    rev = power([3*v/(2*j+3) for j, v in enumerate(integrand)], Q(2, 3))
    phi = [power(rev, -j-1)[j]/(j+1) for j in range(m+1)]
    t = power(mul(phi, power([Q(1)]+phi[:-1], -1)), Q(1, 2))
    amp = power(mul([(2*j+1)*v for j, v in enumerate(t)], power(t, -1)), Q(1, 2))
    data, endpoint = kernels(tau, m)
    assert endpoint == rev
    # Compare (t_v+t_1) K_top with A_v A_1 (t_v-t_1), z=1.
    # After multiplication by 1+v, degree at order j is at most 2*j+1.
    for v in range(2*m+2):
        a = [Q(v-1, v+1)]
        for j, p in enumerate(data[1:], 1):
            a.append(sum(c*v**k for (i, k), c in p.items() if i+k == 2*j))
        left = mul(a, [x*(v**(2*j+1)+1) for j, x in enumerate(t)])
        right = mul(amp, [x*v**(2*j) for j, x in enumerate(amp)],
                    [x*(v**(2*j+1)-1) for j, x in enumerate(t)])
        assert left == right


def run(m=5):
    # The other implementation is used only for the final comparison.
    from check_exterior import corrections

    discrete_checks()
    for i in range(2*m+1):
        top_check(Q(i, 2*m), 2*m)
    print(f"Top kernel factorization through order {2*m} passed")
    for i in range(m+1):
        tau = Q(i, m)
        actual = contour(tau, m)
        for j, (op, other) in enumerate(zip(actual, corrections(tau, m), strict=True), 1):
            leading(op, tau, j)
            assert op == other, (tau, j, op, other)
    print(f"Order {m}: rank {len(interpolation(m)[0])}, {m+1} shapes, both reductions and derivative formulas agree")


if __name__ == "__main__":
    run()
