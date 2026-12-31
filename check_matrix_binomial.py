"""Exact walk and tensor checks for matrix-binomial.md. Standard library only."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement, permutations, product
from math import comb, factorial, prod


def partitions(m, limit=None):
    if not m:
        yield ()
        return
    for part in range(min(m, limit or m), 0, -1):
        for rest in partitions(m-part, part):
            yield (part,)+rest


def words(counts):
    """Count cyclic words with specified visits by their nonloop edge powers."""
    @lru_cache(None)
    def extend(start, end, remaining):
        if not any(remaining):
            return {() if start == end else (tuple(sorted((start, end))),): 1}
        out = Counter()
        for i, count in enumerate(remaining):
            if count:
                rest = remaining[:i]+(count-1,)+remaining[i+1:]
                edge = () if i == end else (tuple(sorted((end, i))),)
                for key, weight in extend(start, i, rest).items():
                    out[tuple(sorted(key+edge))] += weight
        return out

    # Start on the pole, then restore all distinguished origins by cyclicity.
    data = extend(0, 0, (counts[0]-1,)+counts[1:])
    answer = Counter()
    for graph, weight in data.items():
        total, rem = divmod(sum(counts)*weight, counts[0])
        assert rem == 0
        answer[graph] = total
    assert sum(answer.values()) == factorial(sum(counts))//prod(map(factorial, counts))
    return answer


def walk_coefficients(parts):
    """Extract the two coefficients by general one-trace reduction of each graph."""
    base = (sum(parts),)+parts
    target = tuple((0, i) for i in range(1, len(base)) for _ in range(2*base[i]))
    leading = words(base)[target]
    # The second output indexes the coefficient by its denominator shift,
    # with special keys for contributions from loops and one external label.
    terms = Counter()
    for j in range(len(base)+1):
        extra = j == len(base)
        counts = base+(1,) if extra else tuple(k+(i == j) for i, k in enumerate(base))
        for graph, mult in words(counts).items():
            if graph == target:
                terms['loop'] += mult
                continue
            if len(graph) != len(target)+1:
                continue
            neighbors = [a+b-j for a, b in graph if j in (a, b)]
            multiplicities = Counter(neighbors)
            for a, b in multiplicities.items():
                for x, y in multiplicities.items():
                    if x <= a:
                        continue
                    edges = list(graph)
                    edges.remove(tuple(sorted((a, j))))
                    edges.remove(tuple(sorted((x, j))))
                    edges.append((a, x))
                    if tuple(sorted(edges)) == target:
                        terms['external' if extra else 4*base[j]] += mult*b*y
    return leading, terms


def check_stars():
    count = 0
    for m in range(2, 6):
        for parts in partitions(m):
            if len(parts) > 3 and m > 4:
                continue
            a, terms = walk_coefficients(parts)
            assert a == 2*factorial(m)//prod(map(factorial, parts))
            scale = (2*m+1)*a
            predicted = Counter(loop=scale, external=scale)
            for k in parts:
                predicted[4*k] += Q(scale*(m-k)*(2*k+1), m)
            assert terms == predicted, (parts, terms, predicted)
            # Sum the leading 1/n corrections after subtracting the pair.
            delta = sum(terms.values())/Q(scale) - 2 + 1-len(parts)
            assert delta == Q(2*(m*m-sum(x*x for x in parts)), m)
            count += 1
    assert words((3, 3, 3))[((0, 1),)*3+((0, 2),)*3+((1, 2),)*3] == 132
    print(count, "star shapes at two successive trace orders and 132 sixth triangle words")


# A tensor monomial is a partition of six positions into blocks carrying
# one projected coordinate axis each. Symmetrize by all distinct partitions.
TYPES = ((6,), (3, 3), (4, 2), (2, 2, 2))


def assignments(shape):
    labels = tuple(i for i, k in enumerate(shape) for _ in range(k))
    reps = set()
    for row in permutations(labels):
        ids = {}
        reps.add(tuple(ids.setdefault(x, len(ids)) for x in row))
    return sorted(reps)


ROWS = tuple(assignments(shape) for shape in TYPES)


@lru_cache(None)
def graphs(types):
    """Count index-equality patterns for products traced on triples."""
    out = Counter()
    for local in product(*(ROWS[i] for i in types)):
        offset, rows = 0, []
        for row in local:
            rows.append(tuple(x+offset for x in row))
            offset += max(row)+1
        edges = [tuple(sorted(pair)) for i, row in enumerate(rows)
                 for pair in zip(row[3:], rows[(i+1) % len(rows)][:3])]
        out[tuple(sorted(edges))] += 1
    return out


@lru_cache(None)
def expansion(edges):
    """For the centered axes expand every edge as equality minus 1/m."""
    size = 1+max(max(edge) for edge in edges)
    # A state is a partition of vertices and a count of omitted equalities.
    states = {(tuple(range(size)), 0): 1}
    for (a, b), power in Counter(edges).items():
        nxt = Counter()
        for (groups, missed), coeff in states.items():
            merged = tuple(groups[a] if x == groups[b] else x for x in groups)
            for omitted in range(power+1):
                key = groups if omitted == power else merged
                nxt[key, missed+omitted] += coeff*comb(power, omitted)
        states = nxt
    return collect((len(set(groups))-k, val*(-1)**k)
                      for (groups, k), val in states.items())


def collect(items):
    out = Counter()
    for key, weight in items:
        out[key] += weight
    return {i: x for i, x in out.items() if x}


@lru_cache(None)
def trace_power(types, centered):
    patterns = graphs(types)
    # With uncentered axes, count connected components of the equality graph.
    def terms(edges):
        if centered:
            return expansion(edges)
        ids = list(range(1+max(max(edge) for edge in edges)))
        for a, b in edges:
            ids = [ids[a] if i == ids[b] else i for i in ids]
        return {len(set(ids)): 1}

    mass = sum(patterns.values())
    poly = collect((j, multiplicity*c) for edges, multiplicity in patterns.items()
                      for j, c in terms(edges).items())
    return {j: Q(a, mass) for j, a in poly.items()}


def tensors(n, centered):
    m = Q(n+centered)
    r = n/m
    # Harmonic parts of S_6 and S_3^2. The latter is only used after centering.
    v = (1, 0, -15*r/(n+8), 30*r*r/((n+8)*(n+4)))
    w = (0, 1, Q(-9, n+8), (21*n+24)/(m*(n+8)*(n+4)))
    vals = {ts: sum(coef*m**degree for degree, coef in trace_power(ts, centered).items())
            for length in (2, 3) for ts in combinations_with_replacement(range(4), length)}

    def trace(*tensors):
        return sum(prod(t[i] for t, i in zip(tensors, ids))*vals[tuple(sorted(ids))]
                   for ids in product(range(4), repeat=len(tensors)))

    a = trace(v, v)
    assert a > 0
    # Independent degree-six norm from the monic zonal evaluated on the axes.
    def zonal(t):
        return t**6-15*r*r*t**4/(n+8)+45*r**4*t*t/((n+8)*(n+6))-15*r**6/((n+8)*(n+6)*(n+4))

    assert a == m*zonal(r)+m*(m-1)*zonal(-centered/m)
    score = trace(v, v, v)**2/a**3
    if not centered:
        # Ben Ali Zinati, Codello and Zanusso (5.8), quadratic part only.
        # Divide by its value on S_6 alone to match symmetrized contraction.
        sigma1, sigma2 = v[3], v[2]
        beta = (75+60*sigma1+120*sigma2+(n+32)*sigma2**2)/75
        assert trace(v, v, v) == a*beta
        return score
    ratio = trace(v, w)/a
    u = tuple(x-ratio*y for x, y in zip(w, v))
    b = trace(u, u)
    assert trace(v, u) == 0 and b > 0
    return (score+3*trace(v, v, u)**2/(a*a*b)
            +3*trace(v, u, u)**2/(a*b*b)+trace(u, u, u)**2/b**3)


# H is the numerator of the difference with the common denominator
# 1000*n*(n-4)*(n-3)*(n-2)*(n-1)*(n+1)*(n+4)*(n+8)^3.
H = (-25804800, 190156800, 122923520, 9215360, -14454304, -787992,
     378396, 16716, -1883, 46, 1)


def formulas(n):
    denom = n*(n-2)*(n-1)*(n+4)*(n+8)**3
    x = Q((n-4)**2*(n*n+3*n-16)**2, denom)
    correction = Q(sum(a*n**j for j, a in enumerate(H)), 1000*denom*(n-4)*(n-3)*(n+1))
    return x, x+correction


def polarize(n, centered):
    # Independent small-dimension calculation. Expand the homogeneous
    # polynomials on the redundant ambient coordinates, then multiply
    # the explicit matrices on unordered triples with their multiplicities.
    m = n+centered
    r = Q(n, m)

    def multiply(left, right):
        return collect((tuple(sorted(x+y)), a*b)
                       for x, a in left.items() for y, b in right.items())

    def sums(k):
        out = Counter()
        for i in range(m):
            linear = {(j,): Q(int(i == j))-Q(centered, m) for j in range(m)}
            power = {(): 1}
            for _ in range(k):
                power = multiply(power, linear)
            out.update(power)
        return out

    s2 = sums(2)
    s3 = sums(3)
    s42 = multiply(sums(4), s2)
    s222 = multiply(multiply(s2, s2), s2)
    keys = list(combinations_with_replacement(range(m), 3))

    def orders(key):
        return factorial(len(key))//prod(map(factorial, Counter(key).values()))

    def matrix(terms):
        coeffs = collect((key, Q(w*val, orders(key)))
                         for w, term in terms for key, val in term.items())
        return [[coeffs.get(tuple(sorted(x+y)), 0)*orders(y) for y in keys] for x in keys]

    def dot(left, right):
        return sum(a*b for row, col in zip(left, zip(*right)) for a, b in zip(row, col))

    def square(t):
        cols = list(zip(*t))
        return [[sum(a*b for a, b in zip(row, col) if a and b) for col in cols] for row in t]

    a = matrix([(1, sums(6)), (-15*r/(n+8), s42), (30*r*r/((n+8)*(n+4)), s222)])
    a2 = square(a)
    x = dot(a, a)
    result = dot(a2, a)**2/x**3
    if not centered:
        return result
    b = matrix([(1, multiply(s3, s3)), (Q(-9, n+8), s42),
                (Q(21*n+24, m*(n+8)*(n+4)), s222)])
    t = dot(a, b)/x
    b = [[u-t*v for u, v in zip(row, other)] for row, other in zip(b, a)]
    y = dot(b, b)
    b2 = square(b)
    return (result+3*dot(a2, b)**2/(x*x*y)
            +3*dot(b2, a)**2/(x*y*y)+dot(b2, b)**2/y**3)


def check_sixth():
    assert tuple(map(len, ROWS)) == (1, 10, 15, 15)
    # The cross-multiplied identities have degree at most 130.
    for n in range(5, 136):
        x, y = tensors(n, False), tensors(n, True)
        assert (x, y) == formulas(n) and y > x > 0
    for j in range(len(H)):
        assert sum(a*comb(i, j)*6**(i-j) for i, a in enumerate(H) if i >= j) > 0
    assert polarize(5, False) == formulas(5)[0]
    assert polarize(5, True) == formulas(5)[1]
    print("131 exact evaluations for both identities and the hypercubic coefficient. Direct matrices agree at n=5.")
    for n in (5, 16, 64, 512, 1000, 10000):
        x, y = formulas(n)
        print(f"n={n:5} signed={float(x):.8f} centered={float(y):.8f}")


if __name__ == "__main__":
    check_stars()
    check_sixth()
