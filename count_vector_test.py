"""Joint count diagnostics near the integrability endpoint for both symmetries."""
from fractions import Fraction
from math import comb

import numpy as np
from mpmath import mp

from exterior_test import derivatives
from ordered_test import coefficients, parameters, pins


def finite(size, beta, s, digits):
    # Size is the underlying orthogonal dimension, also for the continued case.
    with mp.workdps(digits):
        levels = size if beta == 1 else (size-1)//2
        alpha = -1+1/mp.mpf(levels)**2
        d = 2*alpha+1 if beta == 1 else alpha-1
        t, h, tau = parameters(size, d, s)
        assert t > 0
        a = pins(size, d, t)
        out = [mp.zero]*(levels+1)
        for i, x in enumerate(a):
            if beta == 4 and i % 2:
                continue
            for k in range(i//2+1):
                c = (-1)**k*comb(i//2, k)*x
                if beta == 1:
                    out[2*k] += c
                    if i % 2:
                        out[2*k+1] -= c
                else:
                    out[k] += c
        assert min(out) >= 0 and abs(sum(out)-1) < mp.mpf("1e-50")
        return out, float(h), Fraction.from_float(float(tau))


def airy_grid(beta, s, points, nodes):
    # The roots are taken separately at each angle. Changing their signs
    # exchanges the two terms without changing the reconstructed count law.
    radius = 1.6
    values = []
    for z in radius*np.exp(2j*np.pi*np.arange(points)/points):
        w = np.sqrt(1-(z*z if beta == 1 else z))
        plus, minus = [derivatives(s, t, 5, nodes) for t in (w, -w)]
        packet = (plus+minus)/2
        if beta == 1:
            packet += (z-1)*(minus-plus)/(2*w)
        values.append(packet)
    fft = np.fft.fft(np.array(values), axis=0)/points
    return fft[:20]/radius**np.arange(20)[:, None]


def probabilities(grid, s, tau, h):
    terms = [grid[:, 0]]
    for j, op in enumerate(coefficients(tau), 1):
        terms.append(h**j*sum(float(x)*s**r*grid[:, k] for (r, k), x in op.items()))
    return np.cumsum(terms, axis=0)


def run():
    s = -2
    weight = 1.25**np.arange(20)
    print("beta, levels, weighted errors through orders 0, 2, 5, grid discrepancy")
    for beta in (1, 4):
        grid1 = airy_grid(beta, s, 32, 60)
        grid2 = airy_grid(beta, s, 48, 92)
        for size in (7, 11, 15, 17):
            low, h, tau = finite(size, beta, s, 110)
            high, _, _ = finite(size, beta, s, 160)
            assert max(abs(x-y) for x, y in zip(low, high)) < mp.mpf("1e-55")
            true = np.zeros(20)
            true[:len(high)] = high
            a, b = [probabilities(g, s, tau, h) for g in (grid1, grid2)]
            diff = max(abs(a-b)@weight)
            error = abs(b-true)@weight
            assert diff < 1e-8
            print(beta, len(high)-1, *(f"{error[i]:.5g}" for i in (0, 2, 5)),
                  f"{diff:.2g}", flush=True)


if __name__ == "__main__":
    run()
