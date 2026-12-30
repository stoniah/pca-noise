"""Exact integer tails for the lattice counterexample in smoothing.md."""
from fractions import Fraction
from itertools import product
from math import ceil, prod, sqrt
from statistics import NormalDist

SIGNS = list(product((-1, 1), repeat=3))
P = {2: 4, -4: 4, 8: 1}  # product times three and weight out of nine


def design(n, z):
    m = n-3
    s = m % 2 + 2*ceil((z*sqrt(m)+.5-m % 2)/2)
    k = min(m//2, max(0, round((((s-.5)/z)**2-m)/6)))*2
    return m, k, s


def counts(m, k):
    # Coefficients of (1+x)^(m-k) (1+x^2)^k by logarithmic differentiation.
    a = m-k
    seq = [1]
    for j in range(1, m+k+1):
        next_num = (a-j+1)*seq[-1]
        if j >= 2:
            next_num += (2*k-j+2)*seq[-2]
        if j >= 3:
            next_num += (m+k-j+3)*seq[-3]
        val, rem = divmod(next_num, j)
        assert not rem and val >= 0
        seq.append(val)
    assert seq == seq[::-1] and sum(seq) == 1 << m
    for j in range(len(seq)-2, -1, -1):
        seq[j] += seq[j+1]
    return seq


def exact(n, alpha=Fraction(1, 20)):
    m, k, s = design(n, NormalDist().inv_cdf(1-float(alpha)/2))
    seq = counts(m, k)

    def above(t):
        # Number with 3*background >= t.
        j = (t+3*(m+k)+5)//6
        return seq[max(0, j)] if j < len(seq) else 0

    def tail(t, shift):
        if t <= 0:
            return 1 << m
        return above(3*t-shift)+above(3*t+shift)

    total = 0
    cuts = set()
    for w in product(P, repeat=3):
        shifts = [sum(a*b for a, b in zip(w, sign)) for sign in SIGNS]
        left, right = -1, (m+k+12)//2
        while right-left > 1:
            mid = (right+left)//2
            exceeds = sum(tail(2*mid+m % 2, t) for t in shifts)
            if exceeds*alpha.denominator <= (8 << m)*alpha.numerator:
                right = mid
            else:
                left = mid
        cut = 2*right+m % 2
        cuts.add(cut)
        total += prod(P[t] for t in w)*tail(cut, sum(w))
    return Fraction(total, 729 << m), cuts, s


def brute(n):
    m, k, _ = design(n, NormalDist().inv_cdf(.975))
    background = [3]*(m-k)+[6]*k
    signs = list(product((-1, 1), repeat=n))
    rejected = 0
    for w in product(P, repeat=3):
        weights = background+list(w)
        ref = [abs(sum(v*t for v, t in zip(weights, u))) for u in signs]
        for u in product((-1, 1), repeat=m):
            obs = abs(sum(w)+sum(v*t for v, t in zip(background, u)))
            if 20*sum(t >= obs for t in ref) <= len(ref):
                rejected += prod(P[t] for t in w)
    return Fraction(rejected, 729 << m)


if __name__ == "__main__":
    for n in range(5, 11):
        assert exact(n)[0] == brute(n)
    print("Direct sign enumeration agrees at n=5,...,10")
    for n in (64, 256, 1024, 4096, 16384):
        size, cuts, s = exact(n)
        print(n, sorted(cuts), s, float(size), sqrt(n)*(float(size)-.05))
        if n >= 1024:
            assert size > Fraction(1, 20)
        if n == 16384:
            assert cuts == {s}
