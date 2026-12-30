"""Sharp null bounds for the first singular-value sign-flip test.

All probabilities use integer arithmetic. See theory.md for the two noise
models. For connected support the bounds are attainable over magnitudes.
"""
from collections.abc import Callable
from fractions import Fraction
from math import comb, isqrt

Edge = tuple[int, int]


def cycle_rank(edges: set[Edge]) -> int:
    """Count edges closing a cycle in a row-column spanning forest."""
    parent = {}

    def root(v):
        parent.setdefault(v, v)
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v

    cycles = 0
    for i, j in set(edges):
        a, b = root(("row", i)), root(("col", j))
        if a == b:
            cycles += 1
        else:
            parent[a] = b
    return cycles


def dimensions(support: set[Edge], affected: set[Edge], *, adaptive=False):
    """Return (r, d). Sites are fixed after conditioning on magnitudes."""
    if not affected <= support:
        raise ValueError("affected sites must be in the support")
    r = cycle_rank(support)
    d = r - cycle_rank(support - affected) if adaptive else cycle_rank(affected)
    return r, d


def budget_rank(t: int) -> int:
    """Largest d for t affected sites in the independent-groups model."""
    if t < 0:
        raise ValueError("negative budget")
    return t - isqrt(4*t - 1) if t else 0


def sizes(r: int, d: int) -> tuple[int, int]:
    if not 0 <= d <= r:
        raise ValueError("require 0 <= d <= r")
    return 1 << r, 1 << (r - d)


def exact_bound(r: int, d: int, alpha: Fraction) -> Fraction:
    """Bound for the exhaustive upper tail, sharp on connected support."""
    m, length = sizes(r, d)
    if not 0 <= alpha <= 1:
        raise ValueError("require 0 <= alpha <= 1")
    k = (m * Fraction(alpha)) // 1
    return Fraction(min(k, length), length)


def power_sums(length: int, degree: int) -> list[int]:
    """sum(j**p for j in 1..length) via telescoping (j+1)**(p+1)-j**(p+1)."""
    sums = []
    for p in range(degree + 1):
        previous = sum(comb(p+1, k) * sums[k] for k in range(p))
        sums.append(((length+1)**(p+1) - 1 - previous) // (p+1))
    return sums


def mc_bound(r: int, d: int, draws: int, h: int) -> Fraction:
    """Bound for <= h weak exceedances, sharp on connected support.

    h = 0 compares the observed norm strictly against the simulated maximum.
    Equivalently this calibrates the plus-one p-value (1+h)/(1+draws).
    Work is quadratic in draws in integer operations, independent of 2**r
    in operation count. The integers themselves grow with r and draws.
    """
    m, length = sizes(r, d)
    if draws < 1 or not -1 <= h <= draws:
        raise ValueError("require draws >= 1 and -1 <= h <= draws")
    if h == -1:
        return Fraction(0)
    if h == draws:
        return Fraction(1)
    # Expand the binomial CDF and sum each power of j/m over j=1..length.
    sums = power_sums(length, draws)
    den = length * m**draws
    num = den
    for p in range(h+1, draws+1):
        coeff = (-1)**(p+h) * comb(draws, p) * comb(p-1, h)
        num += coeff * sums[p] * m**(draws-p)
    return Fraction(num, den)


def fixed_tail(clean: int, affected: int, reaches: Callable[[int, int], bool],
               *, adaptive=False) -> Fraction:
    """Sharp tail at fixed magnitudes and a fixed score cutoff, for small inputs.

    The arguments of reaches are bit masks encoding the clean and affected
    sign patterns, respectively. Return True when the score meets the cutoff,
    counting ties. At the observed score this gives a robust p-value. Use
    exact comparisons or a certified conservative enclosure for near ties.
    """
    if min(clean, affected) < 0:
        raise ValueError("negative number of signs")
    good, bad = range(1 << clean), range(1 << affected)
    if adaptive:
        count = sum(any(reaches(g, b) for b in bad) for g in good)
    else:
        count = max(sum(reaches(g, b) for g in good) for b in bad)
    return Fraction(count, len(good))


def disconnected_bound(components: list[tuple[int, int]], alpha: Fraction) -> Fraction:
    """Sharp exhaustive bound from (r_i,d_i) per component, for small r_i."""
    if not 0 <= alpha <= 1:
        raise ValueError("require 0 <= alpha <= 1")
    if not components:
        return Fraction(int(alpha == 1))
    data = sorted(sizes(*item) for item in components)
    if any(Fraction(length, m) <= alpha for m, length in data):
        return Fraction(1)

    def optimize(index, budget):
        m, length = data[index]
        limit = (budget * m) // 1
        # Spend all remaining budget on the last (largest) grid.
        if index + 1 == len(data):
            return Fraction(limit, length)
        best = Fraction(0)
        for k in range(limit + 1):
            rest = optimize(index + 1, (budget * m - k) / (m - k))
            risk = Fraction(k, length)
            best = max(best, risk + (1 - risk) * rest)
        return best

    return optimize(0, Fraction(alpha))


def cactus_bound(r: int, cycle_biases: list[Fraction], alpha: Fraction) -> Fraction:
    """Sharp on connected support for independent signs with edge-disjoint
    affected cycles. Supply one product of absolute bias limits per cycle.
    The operation count grows exponentially with the number of such cycles.
    """
    m, copies = sizes(r, len(cycle_biases))
    if not 0 <= alpha <= 1 or any(not 0 <= q <= 1 for q in cycle_biases):
        raise ValueError("require alpha and bias bounds in [0,1]")
    masses = [Fraction(1)]
    for q in cycle_biases:
        masses = [p*(1+s*Fraction(q))/2 for p in masses for s in (1,-1)]
    k = (m * Fraction(alpha)) // 1
    full, rest = divmod(k, copies)
    masses.sort(reverse=True)
    return sum(masses[:full], Fraction(0)) + (
        masses[full] * Fraction(rest, copies) if rest else Fraction(0))


if __name__ == "__main__":
    support = {(i, j) for i in range(3) for j in range(4)}
    for mask in [set(), {(0, 0), (1, 0), (1, 1)},
                 {(i,j) for i in range(2) for j in range(2)},
                 support - {(2, 3)}]:
        r, d = dimensions(support, mask)
        print(f"{len(mask):2} affected, r={r}, d={d}   "
              f"full at 5%: {str(exact_bound(r,d,Fraction(1,20))):>5}   "
              f"maximum of 19: {float(mc_bound(r,d,19,0)):.6f}")
