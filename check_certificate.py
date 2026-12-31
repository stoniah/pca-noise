"""Finite controls for the sorted exterior certificates, using only rationals."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, prod

from check_exterior import add, apply_field, base, convert, field_word, move, parts
from check_modes import mask, mode, parity, weight
from check_schur import even_words, schur_p


@lru_cache(None)
def airy(r):
    # Ordinary t coefficient of exp(t*z^2 - t^2*z + t^3/3).
    out = {}
    for c in range(r // 3 + 1):
        for b in range((r-3*c) // 2 + 1):
            a = r-3*c-2*b
            den = factorial(a)*factorial(b)*factorial(c)*3**c
            add(out, 2*a+b, Q(parity(b), den))
    return out


@lru_cache(None)
def image(r, i):
    # Derivative in x after multiplying by x^r, via z*A(z)*(z-t)^i.
    out = {}
    for t in range(min(r, i)+1):
        for b, a in airy(r-t).items():
            add(out, 1+i-t+b, parity(t)*comb(i, t)*factorial(r)*a)
    return out


@lru_cache(None)
def skew(r):
    # Polynomial part at v=infinity of v*(v-z-t)*A(v)/(v+z-t).
    # In the upper triangle the other part of the numerator has no effect.
    out = {}
    for a in range(r+1):
        for b, c in airy(a).items():
            value = factorial(r)*c
            if a == r:
                add(out, (0, b+1), value)
            for s in range(r-a, b):
                i, j = 1+s-(r-a), b-s
                if i < j:
                    add(out, (i, j), -2*parity(i-1)*comb(s, r-a)*value)
    return out


def bit_sign(b, i):
    return parity((b & ((1 << i)-1)).bit_count())


@lru_cache(None)
def apply_bit(r, b):
    out = {}
    for (i, j), a in skew(r).items():
        pair = (1 << i) | (1 << j)
        if not b & pair:
            add(out, b | pair, a*bit_sign(b, i)*bit_sign(b, j))
    for i in range(b.bit_length()):
        if b >> i & 1:
            rest = b ^ (1 << i)
            for j, a in image(r, i).items():
                if not rest >> j & 1:
                    add(out, rest | (1 << j), a*bit_sign(b, i)*bit_sign(rest, j))
    return out


@lru_cache(None)
def state(u):
    if not u:
        return {0: Q(1)}
    out = {}
    for b, a in state(u[1:]).items():
        for v, c in apply_bit(u[0]//2, b).items():
            add(out, v, a*c)
    return out


@lru_cache(None)
def dual(u, b):
    if not u:
        return Q(b == 0)
    if sum(u) != weight(b):
        return Q(0)
    return sum(a*dual(u[1:], j) for j, a in mode(-u[0], b).items())


def solve(w):
    # Subtract the entire field product at each nonzero extracted coefficient.
    rem = {mask(w): Q(1)}
    coeffs, op = {}, {}
    for d in range(sum(w), 0, -1):
        block = {b: a for b, a in rem.items() if weight(b) == d}
        if not block:
            continue
        for u in parts(d):
            norm = prod(factorial(k)*Q(m, 2)**k for m, k in Counter(u).items())
            t = sum(a*dual(u, b) for b, a in block.items()) / norm
            if t:
                coeffs[u] = t
                for b, a in state(u).items():
                    add(rem, b, -t*a)
                for key, a in field_word(u)[1].items():
                    add(op, key, t*a)
        assert all(weight(b) < d for b in rem)
    assert not rem
    return coeffs, op


def run(bound=10):
    assert bound >= 5
    basis = list(even_words(bound))
    assert Counter(map(sum, basis)) == Counter(
        sum(u) for d in range(bound+1) for u in parts(d))
    actions = expansions = lower = 0
    for r in range(6):
        assert skew(r) == base(r)
        for i in range(bound+1):
            assert image(r, i) == move(r, i)
        for w in basis:
            expected = apply_field(r, {w: Q(1)})
            assert apply_bit(r, mask(w)) == {mask(v): a for v, a in expected.items()}
            actions += 1
    for d in range(1, bound+1):
        for u in parts(d):
            assert state(u) == {mask(w): a for w, a in field_word(u)[0].items()}
    for w in basis:
        if not w:
            continue
        coeffs, op = solve(w)
        assert op == convert({w: Q(1)})
        assert all(k > 0 and k+2*p <= sum(w) for p, k in op)
        assert {u: a for u, a in coeffs.items() if sum(u) == sum(w)} == schur_p(w)
        lower += any(sum(u) < sum(w) for u in coeffs)
        expansions += 1
    # Lower words can be visible to a low-cost test before top subtraction.
    low = mask((0, 2))
    assert state((5,))[low] == -2
    assert sum(a*dual((1, 1), b) for b, a in state((5,)).items()) == -1
    # A full product is order-sensitive even though its top part commutes.
    reversed_pair = apply_field(1, apply_field(0, {(): 1}))
    expected = dict(field_word((1, 3))[0])
    add(expected, (0, 1), -1)
    assert reversed_pair == expected
    assert solve((0, 5))[0] == {
        (1, 1, 1, 1, 1): Q(2, 15), (1, 1, 3): Q(2, 3),
        (5,): Q(1, 5), (1, 1): Q(2, 5)}
    print(f"Weight {bound}: {actions} actions, {expansions} expansions, "
          f"{lower} requiring lower words")


if __name__ == "__main__":
    run()
