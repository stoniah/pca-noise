"""Rational controls for mixed-gaps.md. Only the standard library."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import comb, factorial, prod


EDGES = tuple(combinations(range(4), 2))


def join(*words):
    return tuple(sorted(sum(words, ())))


def strand(i, j):
    return (tuple(sorted((i, j))),) if i != j else ()


@lru_cache(None)
def links(neighbors):
    """Pair slots at an integrated vertex. Retain all multiplicities."""
    if not neighbors:
        return ((),)
    return tuple(join(strand(neighbors[0], b), rest)
                 for j, b in enumerate(neighbors[1:], 1)
                 for rest in links(neighbors[1:j]+neighbors[j+1:]))


def sphere(n):
    @lru_cache(None)
    def mean(w):
        if not w:
            return Q(1)
        deg = [sum(i in e for e in w) for i in range(4)]
        if any(d % 2 for d in deg):
            return Q(0)
        d, v = min((d, i) for i, d in enumerate(deg) if d)
        rest = tuple(e for e in w if v not in e)
        nb = tuple(i+j-v for i, j in w if v in (i, j))
        return sum(mean(join(rest, extra)) for extra in links(nb))/prod(range(n, n+d, 2))

    # R/(kn)^2, with both orderings. Each edge has just one complement.
    terms = []
    for e, f in zip(EDGES, reversed(EDGES)):
        assert set(e).isdisjoint(f)
        terms.extend([(join((e, e), (f, f)), Q(1)), ((e, e), -Q(2, n)), ((), Q(1, n*n))])

    def R(w):
        return sum(c*mean(join(m, w)) for m, c in terms)

    def gradient(w):
        # Integrate Gamma(R/(kn)^2, monomial) / 4 by differentiating
        # each cosine. The repeated slot contributes the tangent projection.
        total = Q()
        for e, f in zip(EDGES, reversed(EDGES)):
            for a, g in enumerate(w):
                rest = w[:a]+w[a+1:]
                for v in set(g).intersection(e):
                    link = strand(sum(e)-v, sum(g)-v)
                    for suffix, c in [((f, f), Q(1)), ((), -Q(1, n))]:
                        u = join(rest, (e,), suffix)
                        total += c*(mean(join(u, link))-mean(join(u, (e, g))))
        return total/(2*n)

    count = nonzero = 0
    for degree in range(9):
        for w in combinations_with_replacement(EDGES, degree):
            if any(sum(i in e for e in w) % 2 for i in range(4)):
                continue
            t = R(w)
            assert t == gradient(w)
            count += 1
            nonzero += bool(t)
    k2 = Q(n+2, (n-1)*12)
    var = (k2*n*n)**2*sum(c*R(m) for m, c in terms)
    dim = (n-1)*(n+2)//2
    assert var == Q(4, 36)*(3+Q(6, dim))
    assert R(()) == 0 and R(((0, 1),)*4) == 0 and nonzero > 0
    return count, nonzero


def gaussian():
    """n=4,p=3. Integrate the ordered eigenvalue density in gap variables."""
    @lru_cache(None)
    def integral(a, b, c):
        # x1=u+v+t, x2=v+t, x3=t. Vandermonde u*v*(u+v).
        if min(a, b, c) < 0:
            return Q()
        out = Q()
        for i in range(a+1):
            for j in range(a-i+b+1):
                k = a-i+b-j+c
                for di, dj in [(2, 1), (1, 2)]:
                    out += (comb(a, i)*comb(a-i+b, j)
                            * Q(factorial(i+di), 2**(i+di+1))
                            * Q(factorial(j+dj), 4**(j+dj+1))
                            * Q(factorial(k), 6**(k+1)))
        return out

    def moment(powers, shift=None, step=0):
        return integral(*(a+(step if l == shift else 0) for l, a in enumerate(powers)))

    def trace(powers):
        # H without kn/2. mu_+=2, n=4, and V_i=x_i(x_i-2).
        return 6*moment(powers)+sum(moment(powers, l, 2)-4*moment(powers, l, 1)
                                    for l in range(3))

    def flow(powers, tail=False):
        return sum(d*(moment(powers, l, 1)-2*moment(powers))
                   for l, d in enumerate(powers) if not tail or l == 2)

    count = missed = 0
    for a in range(8):
        for b in range(8):
            for c in range(4):
                powers = (a, b, c)
                assert 2*trace(powers) == flow(powers)
                count += 1
                # Insert x3 times the common derivative of a top-two monomial.
                if c == 1 and a+b:
                    parts = [(a, (a-1, b, 1)), (b, (a, b-1, 1))]
                    assert sum(m*(2*trace(w)-flow(w)) for m, w in parts if m) == 0
                    missed += bool(sum(m*flow(w, True) for m, w in parts if m))
    assert missed > 0
    return count, missed


if __name__ == "__main__":
    checks = [sphere(n) for n in (2, 3, 5, 11)]
    print("Spherical comparisons, nonzero:", checks)
    print("Laguerre comparisons, missing tail detected:", gaussian())
