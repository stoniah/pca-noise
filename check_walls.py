"""Rational test of the single-collision contributions in edge-walls.md.

Real Wishart, n=p+1, in x=n*y/2. All integrals omit the same normalizer.
Use zero-based indices for roots and gaps. No external dependencies.
"""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial


def gap_poly(p, shifted=(), wall=None, moved=0):
    """Expand a shifted Vandermonde or its quotient and directional derivative.

    A monomial key has p gap powers (the last gap is the bottom root)
    and one extra exponent. For a shift it records the Taylor degree.
    On a wall it records first order in translation of the top moved roots.
    """
    poly = {(0,) * (p + 1): 1}
    for i, j in combinations(range(p), 2):
        if wall == i and j == i + 1:
            continue
        if wall is None:
            extra = sum(i <= k < j for k in shifted)
        else:
            extra = int(i < moved <= j)
        out = defaultdict(int)
        for key, coeff in poly.items():
            for k in range(i, j):
                if k != wall:
                    out[key[:k] + (key[k] + 1,) + key[k+1:]] += coeff
            if extra and key[-1] < (2 if wall is None else 1):
                out[key[:-1] + (key[-1] + 1,)] += extra * coeff
        poly = out
    return poly


def integrate(poly, rates, wall=None):
    """Independent factorial integrals in all free consecutive gaps."""
    ans = [Q(0), Q(0), Q(0)]
    for key, coeff in poly.items():
        numerator, denominator = coeff, 1
        for j, rate in enumerate(rates):
            if j != wall:
                numerator *= factorial(key[j])
                denominator *= rate ** (key[j] + 1)
        ans[key[-1]] += Q(numerator, denominator)
    return ans


def hard_endpoint():
    """For p=3 and r=2 the extra root reaches zero. Keep the boundary flux."""
    opened = gap_poly(3, shifted=(1,))
    tied = gap_poly(3, wall=1, moved=3)
    normalizer = integrate(opened, (1, 2, 3))[0]
    assert normalizer == Q(1, 4)
    for a, b in product(range(5), repeat=2):
        # exp(-a*(x_1-x_2) - b*x_2), with d=x_1-x_2, y=x_2.
        rates = (1 + a, 2 + b, 3 + b)
        c0, c1, c2 = integrate(opened, rates)
        lam = rates[1]
        mass = (-c2 + lam * c1 - lam**2 * c0 / 2) / normalizer
        b0, b1, _ = integrate(tied, rates, 1)
        interior = (3 * b0 - b1) / (2 * normalizer)
        boundary = -Q(4, (1 + a)**3)
        assert mass == Q(4, (1 + a)**3 * (3 + b))
        assert interior == 3 * mass
        assert interior + boundary == -b * mass
        if a == b == 0:
            assert interior - boundary == 8
    print("25 hard-endpoint probes, limiting variation coefficient 8")


def main():
    checks = failed = blind = 0
    for p in (3, 4, 5):
        r = p - 2
        m = r + 1
        cuts = [s for k in range(1, r + 1) for s in combinations(range(r), k)]
        shifted = {s: gap_poly(p, shifted=s) for s in cuts}
        tied = {i: gap_poly(p, wall=i, moved=m) for i in range(r)}
        frozen = gap_poly(p, wall=r-1, moved=r)
        constants = []
        for a in product(range(3), repeat=r):
            rates = [j + 1 + sum(a[:j+1]) for j in range(p)]
            # The test is exp(-sum a_j*x_j). The last two coefficients are zero.
            trace = [integrate(tied[i], rates, i) for i in range(r)]
            for s in cuts:
                # Translate every cut gap by delta in the complementary event.
                c0, c1, c2 = integrate(shifted[s], rates)
                lam = sum(rates[i] for i in s)
                assert c1 == lam * c0
                mass = -c2 + lam * c1 - lam**2 * c0 / 2
                assert mass > 0 and mass == sum(trace[i][0] for i in s) / 2
                # Project the signed derivative after moving the extra root.
                flux = sum(m * trace[i][0] - trace[i][1] for i in s) / 2
                assert flux == -sum(a) * mass
                checks += 1
                if sum(a) == 0 and len(s) == 1:
                    constants.append(str(mass / c0))
            # Freezing the last member of the tied pair while differentiating
            # the quotient misses the motion of the shrinking interval.
            b0, b1, _ = integrate(frozen, rates, r-1)
            assert b0 == trace[-1][0]
            defect = r * b0 - b1 + sum(a) * b0
            assert defect == a[-1] * b0 / 2
            if a[-1]:
                assert defect != 0
                failed += 1
            else:
                blind += 1
        print(f"p={p}, adjacent wall probabilities / delta^2:", *constants)
    print(f"{checks} mass and flux comparisons, {failed} frozen-tail failures, "
          f"{blind} blind probes")
    hard_endpoint()


if __name__ == "__main__":
    main()
