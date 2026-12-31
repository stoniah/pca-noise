"""Exact finite stress tests for exterior-principal.md."""
from fractions import Fraction as Q
from math import factorial

from check_contour import kernels, mul, power
from check_exterior import add
from check_modes import action, mask, parity, weight


def exponential(rows):
    # Differentiate exp(V) in h. Switch from contour to derivative symbols.
    x = [{0: Q(1)}]
    for n in range(1, len(rows)):
        state = {}
        for j in range(1, n+1):
            for (i, k), a in rows[j].items():
                if i >= k:
                    continue
                pair = mask([i, k])
                c = Q(j, n)*parity(i+k)*a
                for b, value in x[n-j].items():
                    if not b & pair:
                        flips = sum((b % (1 << t)).bit_count() for t in (i, k))
                        add(state, pair | b, parity(flips)*c*value)
        x.append(state)
    return x


def reciprocal(rev):
    # Undo the endpoint reversion by Lagrange inversion.
    phi = [power(rev, -j-1)[j]/(j+1) for j in range(len(rev))]
    root = power(mul([Q(1)]+phi[:-1], power(phi, -1)), Q(1, 2))
    return [-a for a in root[1:]]


def lower(state):
    # Direct shifted exterior indices, plus the 0,1 contraction.
    out = {}
    for b, value in state.items():
        for i in range(1, b.bit_length()):
            if (b >> (i-1)) & 3 == 2:
                add(out, b ^ (3 << (i-1)), value/2 if i == 1 else value)
        if b & 3 == 3:
            add(out, b ^ 3, value/2)
    return out


def probe(d, state):
    for _ in range(d):
        state = lower(state)
    return state.get(0, Q(0))


def run(m=6):
    assert m >= 2
    count = light = invisible = 0
    for tau in [Q(0), Q(1, 2), Q(1), Q(3)]:
        rows, rev = kernels(tau, m)
        x, c = exponential(rows), reciprocal(rev)
        assert c[0] == (tau-3)/5
        for n in range(1, m+1):
            z = action(-1, x[n])
            assert z == lower(x[n])
            for r in range(n):
                for b, a in action(2*r+1, x[n-1-r]).items():
                    add(z, b, -c[r]*a)
            assert all(weight(b) < 2*n-1 for b in z)
            if tau == 1 and n == 2:
                assert z[0] == -Q(311, 1400)
            assert probe(2*n, x[n]) == Q(factorial(2*n), 4**n*factorial(n))*c[0]**n
            # Perturb just the newest c. It always spoils the top vector
            # identity but its scalar reading vanishes precisely when n>1.
            perturb = action(2*n-1, x[0])
            assert perturb and all(weight(b) == 2*n-1 for b in perturb)
            assert probe(2*n-1, perturb) == (Q(1, 2) if n == 1 else 0)
            count += 1
            light += bool(z)
            invisible += n > 1
    print(f"Principal row through order {m}: {count} identities, "
          f"{light} nonzero lower remainders, {invisible} invisible perturbations")


if __name__ == "__main__":
    run()
