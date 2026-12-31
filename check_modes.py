"""Independent finite tests of the algebra in exterior-modes.md."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, prod

from check_exterior import add, apply_field, parts
from check_schur import words


def parity(i):
    return -1 if i % 2 else 1


def mask(w):
    return sum(1 << i for i in w)


def weight(b):
    return sum(i for i in range(b.bit_length()) if b >> i & 1)


def norm(b):
    # The zero index does not affect the squared norm.
    return Q(1, 1 << (b >> 1).bit_count())


def psi(i, b):
    """Action on a bit mask, returning a new mask and its coefficient."""
    bit = 1 << abs(i)
    occupied = bool(b & bit)
    if i == 0:
        return b ^ bit, Q(-1 if occupied else 1, 2)
    if (i > 0) == occupied:
        return b, 0
    s = parity((b & (bit-1)).bit_count())
    return b ^ bit, s if i > 0 else Q(-s*parity(i), 2)


def window(m, b, n):
    out = {}
    for j in range(-n, n):
        c, a = psi(-j, b)
        if a:
            d, k = psi(m+j, c)
            add(out, d, -parity(j)*a*k)
    return out


@lru_cache(None)
def mode(m, b):
    assert m % 2
    # Beyond this cutoff one of the slots annihilates b, and
    # anticommuting the slots gives no scalar at odd frequency.
    n = b.bit_length()+abs(m)+2
    return window(m, b, n)


def action(m, state):
    out = {}
    for b, x in state.items():
        for d, y in mode(m, b).items():
            add(out, d, x*y)
    return out


def run(bound=10):
    # Use both parities, including the zero-only state.
    groups = [[] for _ in range(bound+1)]
    for w in words(bound):
        for v in (w, (0,)+w):
            groups[sum(w)].append(v)
    leading = adjoints = brackets = pairs = 0
    for degree, group in enumerate(groups):
        for w in group:
            b = mask(w)
            for m in range(1, 10, 2):
                direct = apply_field((m-1)//2, {w: 1})
                top = {mask(v): c for v, c in direct.items() if sum(v) == degree+m}
                assert top == mode(m, b) == window(m, b, 35)
                assert mode(-m, b) == window(-m, b, 35)
                leading += 1
                if degree >= m:
                    # Independent weighted transpose of the direct field.
                    transpose = {}
                    for u in groups[degree-m]:
                        a = apply_field((m-1)//2, {u: 1}).get(w, 0)
                        if a:
                            transpose[mask(u)] = a*norm(b)/norm(mask(u))
                    assert mode(-m, b) == transpose
                    adjoints += 1
                for t in range(-9, 10, 2):
                    diff = action(t, mode(m, b))
                    for c, a in action(m, mode(t, b)).items():
                        add(diff, c, -a)
                    assert diff == ({b: Q(m, 2)} if m+t == 0 else {})
                    brackets += 1

    # Compare vacuum extraction to the closed product formula, also at
    # different weights, with no truncation of intermediate states.
    ps = [w for d in range(bound+1) for w in parts(d)]
    for w in ps:
        state = {0: Q(1)}
        for m in reversed(w):
            state = action(m, state)
        target = prod(factorial(k)*Q(m, 2)**k for m, k in Counter(w).items())
        for u in ps:
            trial = state
            for m in u:
                trial = action(-m, trial)
            assert trial.get(0, 0) == (target if u == w else 0)
            pairs += 1
    # Breaking the intermediate-space rule changes the sign at weight 1.
    b = mask((0, 1))
    first = mode(1, b)
    assert first == {mask((0, 2)): 1}
    compressed = {c: x for c, x in first.items() if weight(c) <= 1}
    assert action(-1, compressed).get(b, 0)-action(1, mode(-1, b))[b] == -Q(1, 2)
    # Dropping one endpoint of the vacuum sum halves the border coefficient.
    assert window(1, 0, 1) == {b: Q(1)}
    assert -parity(0)*psi(0, 0)[1]*psi(1, 1)[1] == Q(1, 2)
    print("Neutral modes:", leading, "leading actions,", adjoints,
          "weighted transposes,", brackets, "brackets,", pairs, "vacuum pairs")


if __name__ == "__main__":
    run()
