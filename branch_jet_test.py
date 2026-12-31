"""Numerical checks of the first three signed count coefficients in branch-jets.md."""
from math import factorial

import numpy as np
from mpmath import mp
from scipy.special import airy, roots_legendre

from ordered_test import parameters, pins, upper


def first_three(n, d, x):
    # Integrate only the 1-, 2- and 3-site minors. Uses monomial moments,
    # the same Laguerre convention and tridiagonal matrix as ordered_test.
    a = (d+1)/2
    pair, one = upper(n, a, x)
    basis = mp.matrix(n)
    for i in range(n):
        basis[i, 0] = mp.binomial(i+d, i)
        for k in range(1, i+1):
            basis[i, k] = basis[i, k-1]*(k-1-i)/(k*(k+d))
    w = basis*mp.matrix(one)
    j = basis*mp.matrix(pair)*basis.T
    c = (-1)**(n-1)*mp.power(2, -a)*mp.gamma(mp.mpf(n+1)/2)/mp.gamma((n+d)/2)
    two = three = mp.zero
    for i in range(n-1):
        link = -mp.factorial(i+1)*mp.rgamma(i+1+d)/4
        two += link*j[i, i+1]
        if i+2 < n:
            three -= c*link*(j[i, i+1]*w[n-1]-j[i, n-1]*w[i+1]+j[i+1, n-1]*w[i])
    return [-c*w[n-1], two, three]


def finite(n, t, s, digits):
    with mp.workdps(digits):
        # tau=1/2 is unattainable by two integer dimensions.
        d = (16+12*mp.sqrt(2))*(n-mp.mpf('.5')) if t == .5 else mp.zero
        x, h, tau = parameters(n, d, s)
        assert abs(tau-t) < 100*mp.eps and x > 0
        a = first_three(n, d, x)
        if n <= 10:
            ref = pins(n, d, x)
            assert max(abs(u-v) for u, v in zip(a, ref[1:4])) < mp.mpf('1e-35')
        return float(h), np.array([float(v) for v in a])


def limit(t, s, n):
    # Matrix Taylor coefficients on the truncated interval [0,20].
    nodes, weights = roots_legendre(n)
    x = s+10*(nodes[:, None]+nodes[None, :]+2)
    a, d, _, _ = airy(x)
    w = 10*np.sqrt(np.outer(weights, weights))
    mat = [w*v/factorial(j) for j, v in enumerate([a, d, x*a, a+x*d, 2*d+x*x*a])]

    def mul(b, c):
        return [sum(b[k]@c[j-k] for k in range(j+1)) for j in range(len(b))]

    def trace(b):
        return np.array([v.trace() for v in b])

    mat2 = mul(mat, mat)
    u, v, y = trace(mat), trace(mat2), trace(mul(mat2, mat))
    u2 = np.convolve(u, u)[:5]
    coeff = np.stack([-u, (u2-v)/2, (-np.convolve(u2, u)[:5]+3*np.convolve(u, v)[:5]-2*y)/6])
    f, f1, f2, f3, f4 = (factorial(i)*z for i, z in enumerate(coeff.T))
    c, d = (1-2*t)/5, (t-3)/5
    e, r = (43*t*t-18*t-8)/175, (9*t*t+496*t-744)/700
    b = -2*(4*t*t+26*t-39)/175
    out = np.stack([f, c*s*s*f1+d*f2,
                     (e*s**3+r)*f1+(b*s+c*c*s**4/2)*f2+c*d*s*s*f3+d*d*f4/2])
    if s == 0:
        # Bornemann II (B.7) is the antiderivative vanishing at infinity.
        a0, a1 = airy(0.)[:2]
        anchor = [-1/6, d*a1/2, (23*t*t+412*t-618)*a0/1400]
        assert np.max(abs(out[:, 0]-anchor)) < 1e-10
    return out


def diagnostic(n, t, cuts, nodes, digits):
    vals = [finite(n, t, s, digits) for s in cuts]
    h = vals[0][0]
    air = np.stack([limit(t, s, nodes) for s in cuts], axis=1)
    finite_vals = np.stack([x for _, x in vals])
    rem = (finite_vals-air[0])/h
    rows = []
    for order in (1, 2):
        norm = np.linalg.norm(air[order], axis=0)
        err = np.linalg.norm(rem-air[order], axis=0)/norm
        sv = np.linalg.svd(rem, compute_uv=False)
        rows.extend([*err, sv[-1], np.linalg.svd(air[order], compute_uv=False)[-1]])
        rem = (rem-air[order])/h
    return np.array(rows), finite_vals, air


def run():
    cuts = [-4, -2.5, -1, 0, 1]
    spread = np.zeros(3)
    print("shape N | error by power, smallest singular values observed/predicted, "
          "at the first then second omitted order")
    for t in (1., .5):
        for n in (9, 18, 36):
            low = diagnostic(n, t, cuts, 68, 5*n+55)
            high = diagnostic(n, t, cuts, 96, 7*n+80)
            delta = [np.max(abs(a-b)) for a, b in zip(low, high)]
            spread = np.maximum(spread, delta)
            print(f"{t:g} {n} |", " ".join(f"{z:.6g}" for z in high[0]), flush=True)
    print("Max changes for reported statistics, finite inputs, Airy inputs:", spread)


if __name__ == "__main__":
    run()
