"""Exact finite checks of wave-ladder.md using only standard Python."""
from fractions import Fraction as Q
from math import comb, factorial, prod

from check_branch import choose
from check_exterior import add, combine, times_x


def shift(p, k=1):
    return {i+k: a for i, a in p.items()}


def physical(N, d):
    # Work in units of the scalar times X^((d-1)/2) exp(-X/2) for V_N.
    def derivative(p):
        return combine((1, {i-1: (i+(d-1)/2)*a for i, a in p.items()}),
                       (Q(-1, 2), p))

    def laguerre(j):
        return {i: (-1)**i*choose(j+d, j-i)/factorial(i) for i in range(j+1)}

    n = N+d
    ell = n+N-1
    v = laguerre(N-1)
    w = combine((-2*N, laguerre(N)))  # B V_+
    u = combine(((N+1)/n, laguerre(N+1)))
    r = derivative(shift(v))
    assert w == combine((1, shift(v)), (-ell, v), (-2, r))
    assert u == combine((1, v), (-1/(n*N), derivative(shift(w))))
    q = combine((ell, v), (1-d*d, shift(v, -1)))
    assert q == combine((1, w), (2, r), (-4, derivative(r)))


def adjoint(c, x):
    # Compute in Q[delta] modulo delta^7, retaining the two extra orders
    # needed when converting a physical location shift to an edge shift.
    a = 1-c
    P = a*c
    one = {0: Q(1)}

    def mul(p, *factors):
        for q in factors:
            result = {}
            for i, b in p.items():
                for j, v in q.items():
                    if i+j < 7:
                        add(result, i+j, b*v)
            p = result
        return p

    def power(p, r):
        assert p[0] == 1
        t = combine((1, p), (-1, one))
        return combine((1, one), (r, t), (choose(r, 2), mul(t, t)),
                       (choose(r, 3), mul(t, t, t)))  # t starts at order >= 2

    def linear(b, j=3):
        return combine((1, one), (b, {j: Q(1)}))

    U = power(linear(2*c*c), Q(1, 2))
    V = power(linear(2*a*a), Q(1, 2))
    R = combine((a, U), (c, V))
    S = combine((c, power(U, -1)), (a, power(V, -1)))
    scale = mul(power(R, -1), power(S, Q(-1, 3)))
    loc = shift(combine((1/P, mul(R, R)), (-1/P, one)), -2)
    t = combine((x, scale), (-x, one), (-1, mul(scale, loc)))
    # E = X/mu. Compute (X-ell+2)/mu with the same physical scaling.
    E = linear(P*x, 2)
    diff = combine((1, E), (-(a*a+c*c), one), (2*P*P, {3: Q(1)}))
    inv = power(mul(linear(c*c/2), linear(a*a/2)), -1)
    A = mul({1: 1/P}, scale, inv, E, diff)
    D = mul({2: 2}, scale, scale, inv, E, E)
    assert A.get(4, 0) == Q(-1, 3)  # sensitive to the derivative of X

    def jet(k, p):
        if k < 0:
            return [0]*4
        for _ in range(k):
            p = mul(p, t)
        return [p.get(i, 0)*Q(1, factorial(k)) for i in range(4)]

    for j in range(1, 5):
        val = [sum(row) for row in zip(jet(j, one),
                                        jet(j-1, A), jet(j-2, D))]
        assert val == [0, 0, 0, Q(4, 3)*{1: x, 3: -1}.get(j, 0)]
    assert jet(2, one)[2]+jet(1, A)[2] == -2  # omit D


def moments():
    for k in range(10):
        for j in range(16):
            p = times_x({j: 1}, k)
            for r in range(1, 10):
                # Differentiate x^k Ai^(j) by Leibniz before converting to jets.
                terms = [(comb(r, i)*prod(range(k-i+1, k+1)),
                          times_x({j+r-i: 1}, k-i)) for i in range(min(k, r)+1)]
                actual = combine(*terms)
                assert actual == shift(p, r) and 0 not in actual
    assert times_x({1: 1})[0] == -1  # dilation without the density factor


if __name__ == "__main__":
    for N in range(1, 16):
        for d in map(Q, ("-5/3", "-1", "0", "1/8", "1", "89/2", "1e25")):
            if N+d > 0:
                physical(N, d)
    for c in map(Q, ("1/2", "3/4", "1/9", "1e-40")):
        for x in map(Q, ("-7", "0", "18", "79/5")):
            adjoint(c, x)
    moments()
    print("Wave ladder: physical shifts, adjoint jets and Airy moments passed")
