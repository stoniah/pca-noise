"""Exact controls for permutation-tail.md. Only standard library arithmetic."""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, prod


def partitions(degrees, limit):
    v = [1] + [0]*limit
    for degree in degrees:
        for i in range(degree, limit+1):
            v[i] += v[i-degree]
    return v


def molien(limit=16):
    # Independent calculation. Remove the cycle containing the first label.
    # A signed cycle averages (1-s*t^j)^-1 over both choices of sign.
    checks = 0
    for signed in (False, True):
        table = [[1]+[0]*limit]
        for m in range(1, 131):
            row = [0]*(limit+1)
            for j in range(1, m+1):
                step = j*(1+signed)
                for k, count in enumerate(table[m-j]):
                    for r in range(k, limit+1, step):
                        row[r] += count
            assert all(x % m == 0 for x in row)
            row = [x//m for x in row]
            table.append(row)
            if m < 4:
                continue
            # Remove the fixed linear coordinate, then radial powers.
            if not signed:
                row = [x - (row[i-1] if i else 0) for i, x in enumerate(row)]
            row = [x - (row[i-2] if i >= 2 else 0) for i, x in enumerate(row)]
            degrees = range(4, 2*m+1, 2) if signed else range(3, m+1)
            assert row == partitions(degrees, limit)
            if m >= 8:
                assert row[4:9:2] == ([1, 1, 2] if signed else [1, 2, 3])
            checks += len(row)
    print("Cycle-index dimension comparisons:", checks)


@lru_cache(None)
def matches(degrees):
    # Fix the partner of the first remaining slot. Never pair within a vertex.
    if not degrees:
        return 1
    counts = list(degrees)
    counts[0] -= 1
    ans = 0
    for j in range(1, len(counts)):
        counts[j] -= 1
        ans += (counts[j]+1)*matches(tuple(sorted(x for x in counts if x)))
        counts[j] += 1
    return ans


def fall(d, k):
    return prod(range(d-k+1, d+1))


def harmonic(d, l):
    return comb(d+l-1, l)-comb(d+l-3, l-2)


def bounds(d, signed):
    a6, a8 = (1, 2) if signed else (2, 3)
    target = Q(a8*factorial(8), (d+7)**8)
    n4, n6 = matches((4,)*4), matches((6,)*4)
    disconnected = 3*factorial(4)**2
    partition = partitions(range(1, 15), 14)
    b = {
        "446": Q(matches((4, 4, 6)), d*fall(d, 7)),
        "466": Q(matches((4, 6, 6))*a6**2*4, d*fall(d, 8)),
        "666": Q(matches((6, 6, 6))*a6**2, fall(d, 9)),
        "four 4": (disconnected + Q(4*(n4-disconnected), d))/fall(d, 8),
        "four 6": Q(a6**4*n6, fall(d, 12)),
        "large slot": Q(factorial(16), factorial(4)*d**12),
    }
    for l in (10, 12, 14):
        b[str(l)] = Q(partition[l]*factorial(l), d**l)
    return {k: v/target for k, v in b.items()}


def certificate():
    totals = [matches(a) for a in ((4, 4, 4), (4, 4, 6), (4, 6, 6),
                                   (6, 6, 6), (4,)*4, (6,)*4)]
    assert totals == [1728, 11520, 129600, 1728000, 368064, 18231609600]
    for l in (4, 6):
        assert matches((l,)*4) == sum(
            (factorial(l)*comb(l, i)*comb(l-i, j))**2
            for i in range(l+1) for j in range(l-i+1))
    print("Loopless pairing counts:", totals)
    for signed in (False, True):
        a6, a8 = (1, 2) if signed else (2, 3)
        d = 128
        ratios = bounds(d, signed)
        assert all(v < Q(23, 25) for v in ratios.values())
        # Compare the triangle and the exact eighth pair to the sixth pair.
        triangle = Q(4*totals[0], d*fall(d, 6))
        assert triangle < Q(a6*factorial(6), (d+5)**6)
        assert Q(a8*factorial(8), d**8) < Q(a6*factorial(6), (d+5)**6)
        assert Q(a6*factorial(6), d**6) < Q(factorial(4), (d+3)**4)
        print("Signed" if signed else "Centered", {k: round(float(v), 6)
                                                    for k, v in ratios.items()})
        # Test the direction of the inequalities also at nonthreshold sizes.
        for n in (d, d+1, 257, 1024, 10**6):
            for l in range(4, 33, 2):
                size = harmonic(n, l)*factorial(l)
                assert n**l <= size <= (n+l-1)**l
            assert all(v <= ratios[k] for k, v in bounds(n, signed).items())


def sixth_test(d, centered):
    # Test the two fourth harmonics against the harmonic part of S6.
    # Polarize the latter on w_i + t w_j and take [t^3]/binom(6,3).
    m = d+int(centered)
    r, s = Q(d, m), -Q(int(centered), m)
    c, b = 15*r/(d+8), 30*r*r/((d+8)*(d+4))
    mass4 = m*(r**4+(m-1)*s**4)-3*r*r*d/(d+2)
    mass6 = m*(r**6+(m-1)*s**6-c*r*(r**4+(m-1)*s**4)+b*r**3)
    assert mass4 >= Q(d, 2) and mass6 > 0

    def mixed(same):
        # Cubic coefficient from S6, S4 times length squared and length^6.
        pairs = ([(1, r, r), (m-1, s, s)] if same
                 else [(1, r, s), (1, s, r), (m-2, s, s)])
        dot = r if same else s

        def moment(l, k):
            return sum(cnt*comb(l, k)*a**(l-k)*z**k for cnt, a, z in pairs)

        fourth = r*moment(4, 3)+2*dot*moment(4, 2)+r*moment(4, 1)
        sixth = (2*dot)**3+12*r*r*dot
        return (moment(6, 3)-c*fourth+b*sixth)/20

    assert m*mixed(True) == mass6
    cross = m*(mixed(True)+(m-1)*mixed(False))
    dot = mass6-Q(int(centered), m)*cross
    ratio = d*dot**2/(mass4**2*mass6)
    assert 0 < ratio <= 1
    return ratio


def matching_mass(d):
    # Rebuild monic zonal polynomials by orthogonality using sphere moments.
    moments = [Q(1)]
    for k in range(1, 8):
        moments.append(moments[-1]*Q(2*k-1, d+2*k-2))

    def integral(a, b):
        return sum(x*y*moments[i+j] for i, x in enumerate(a)
                   for j, y in enumerate(b))

    basis = []
    for k in range(4):
        z = [Q(0)]*k+[Q(1)]  # polynomials in the squared inner product
        for p in basis:
            u = integral(z, p)/integral(p, p)
            for i, x in enumerate(p):
                z[i] -= u*x
        basis.append(z)
    a, b = basis[2:]
    square = [Q(0)]*5
    for i, x in enumerate(a):
        for j, y in enumerate(a):
            square[i+j] += x*y
    triple = integral(square, b)
    assert triple/integral(b, b) == Q(16*(d-2), (d+12)*(d+4))
    mass = triple*Q(prod(d+2*j for j in range(7)), matches((4, 4, 6)))**2
    assert mass == Q(d*(d-2)*(d-1)*(d+1)*(d+2)*(d+3)*(d+10)*(d+12),
                     11520*(d+4))
    return mass


def mixed_block(d, e, mass):
    # Recover the *entire* invariant sextic from the contracted quartics.
    m = d+e
    r, s = Q(d, m), -Q(e, m)
    c = (15*r+9*s)/(d+8)
    b = (2*r*c-3*s*s)/(d+4)
    quartic = m*(r**4+(m-1)*s**4)-3*r*r*d/(d+2)

    def mixed(same):
        def power(l, k):
            z = (r**l+(m-1)*s**l if same else
                 r**(l-k)*s**k+s**(l-k)*r**k+(m-2)*s**l)
            return comb(l, k)*z

        t = r if same else s
        square = sum(power(3, k)*power(3, 3-k) for k in range(4))
        fourth = r*(power(4, 3)+power(4, 1))+2*t*power(4, 2)
        return (power(6, 3)+s*square-c*fourth+b*((2*t)**3+12*r*r*t))/20

    diag, off = mixed(True), mixed(False)
    norm = m*diag-e*(diag+(m-1)*off)
    actual = norm/(quartic**2*mass)
    signed = Q(11520*(d+2), d**2*(d-1)**2*(d+1)*(d+3)*(d+8)*(d+10)*(d+12))
    factor = Q(10*d**3-39*d**2-9*d+148, 10*(d+1)*(d-2)**2)
    assert actual == (signed*factor if e else signed)
    if d >= 128:
        # Projecting only onto the harmonic part of S6 misses a direction.
        test = sixth_test(d, bool(e))/(d*mass)
        assert test <= actual <= Q(11520, d*fall(d, 7))
        assert (test < actual) == bool(e)
    return actual


def run():
    molien()
    dims = list(range(3, 161))+[257, 512, 2048, 10**6]
    for d in dims:
        mass = matching_mass(d)
        for e in (0, 1):
            mixed_block(d, e, mass)
    print("Exact mixed-block tests:", len(dims)*2)
    certificate()
    for centered in (False, True):
        values = [sixth_test(d, centered) for d in (128, 512, 2048, 10**6)]
        assert values[-1] > Q(9999, 10000)
        print("Centered" if centered else "Signed", "scaled sixth test",
              [round(float(v), 8) for v in values])


if __name__ == "__main__":
    run()
