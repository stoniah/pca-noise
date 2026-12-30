"""Verify the correlated null mixture and derivative identity in screening.md."""
from fractions import Fraction as F
from itertools import product
from math import prod


def check(n, t, u, h):
    p, q = t/n, u/n
    w = 1+h
    # Activation mixture. Cells ordered 00, 10, 01, 11.
    law = [0]*4
    for weight, pa, pb in ((1-h, p, q), (h/2, 0, 0), (h/2, 2*p, 2*q)):
        for i in range(4):
            law[i] += weight*(pa if i & 1 else 1-pa)*(pb if i & 2 else 1-pb)
    assert sum(law) == 1 and min(law) >= 0
    assert law == [1-p-q+w*p*q, p-w*p*q, q-w*p*q, w*p*q]
    # Symbolic product differentiation, with the three partials of one row.
    deriv = [[(-1+w*q)/n, (1-w*q)/n, -w*q/n, w*q/n],
             [(-1+w*p)/n, -w*p/n, (1-w*p)/n, w*p/n],
             [p*q, -p*q, -p*q, p*q]]
    basis = [F(), F(), F(), F()]
    value = F()
    partials = [F(), F(), F()]
    for config in product(range(4), repeat=n):
        test = F((sum(i*x for i, x in enumerate(config, 1))**2+config[-1]) % 17, 16)
        value += test*prod(law[x] for x in config)
        for i, x in enumerate(config):
            other = test*prod(law[y] for j, y in enumerate(config) if j != i)
            basis[x] += other/n
            for j in range(3):
                partials[j] += other*deriv[j][x]
    interaction = basis[3]-basis[2]-basis[1]+basis[0]
    assert partials[2] == n*p*q*interaction
    assert basis[3] == (value+(1-p)*partials[0]+(1-q)*partials[1]
                        +(1-w*(p+q-p*q))*interaction)


if __name__ == "__main__":
    for n in range(1, 6):
        for h in (F(), F(1, 3), F(1)):
            check(n, F(n, 7), F(n, 9), h)
    print("Joint activation and all three polynomial derivatives checked exactly")
