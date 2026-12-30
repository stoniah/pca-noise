"""Finite checks for edge-minor.md. The default checks use rational arithmetic."""
from fractions import Fraction as F
from math import comb, factorial, prod


def gap_integrals(n, p):
    # Ordered positive y_i, gaps z_i = y_i - y_{i+1}, y_{p+1}=0.
    # Density polynomial times prod_i exp[-n i z_i/2] (one-based i).
    a = (n-p-1)//2
    assert a >= 0 and n-p == 2*a+1
    root = tuple(range(p))
    repeated = [tuple(range(i, p)) for i in range(p) for _ in range(a)]
    vand = [tuple(range(i, j)) for i in range(p) for j in range(i+1, p)]
    weight = repeated+vand

    def times(f, variables):
        out = {}
        for powers, c in f.items():
            for k in variables:
                v = powers[:k]+(powers[k]+1,)+powers[k+1:]
                out[v] = out.get(v, 0)+c
        return out

    def integral(f):
        return sum(c*prod(factorial(k)*F(2, n*(j+1))**k
                          for j, k in enumerate(powers)) for powers, c in f.items())

    def powers(factors, top):
        f = {(0,)*p: 1}
        for v in factors:
            f = times(f, v)
        values, trace = [], []
        for k in range(top+1):
            values.append(integral(f))
            trace.append(sum(integral(times(f, range(i, p))) for i in range(p)))
            f = times(f, root)
        return values, trace

    y, trace = powers(weight, 5)
    score = [-F(n, 2)*v for v in y]
    # Integrate each pole by dropping its factor of the joint density.
    for j in range(1, p+1):
        multiples = a if j == p else 1
        if multiples == 0:
            continue
        rest = weight.copy()
        rest.remove(tuple(range(j)))
        other, _ = powers(rest, 5)
        score = [u+multiples*v for u, v in zip(score, other)]
    assert score[0] == 0
    for k in range(1, 6):
        assert score[k] == -k*y[k-1]
        radial = (F(n*p, 2)-1)*y[k-1]-F(n, 2)*trace[k-1]
        assert radial == score[k]

    if p == 2:
        # Project onto a random line. Conditional drop is an arcsine times the gap.
        for k in range(1, 6):
            projected = 0
            for j in range(k+1):
                vals, _ = powers(weight+[(0,)]*j, k-j)
                projected += (-1)**j*comb(k, j)*F(comb(2*j, j), 4**j)*vals[-1]
            assert projected == y[0]*prod(F(n+2*i, n) for i in range(k))


def square():
    # n=p=2: T is Gamma(2,1) and R=(y1-y2)/T has density r/sqrt(1-r^2).
    # Run separately for the rational and pi coefficients of all moments.
    for seed, base in [(0, 1), (F(1, 2), 0)]:
        moment = {-1: seed, 0: F(base)}
        for j in range(-1, 9):
            moment[j+2] = F(j+2, j+3)*moment[j]
        def joint(k, shift=0):
            return sum(comb(k, j)*moment[j+shift] for j in range(k+1))/2**k
        for k in range(1, 10):
            # Divide the score identity by E[T^(k-1)].
            score = -joint(k-1)/2-(k+1)*joint(k)+joint(k, -1)
            assert score == -k*joint(k-1)
            # Project y1 - A T R with A arcsine. The minor is exponential.
            line = sum(comb(k, j)*F(comb(2*j, j), 4**j)*(-1)**j*joint(k-j, j)
                       for j in range(k+1))
            assert line == F(base, k+1)


def constants():
    for s in [F(1, 4), F(2, 3), F(9, 10), F(1)]:
        b, g = (1+s)**2, s*s
        c = s/(1+s)
        assert F(1, 2)-(1-g)/(2*b) == c
        assert 1-c-(1-g)/b == c
        assert 1/c == 1+1/s
    # Inverse denominator expansion and the density score must cancel.
    chi = [prod(range(1, 2*j, 2)) for j in range(4)]
    assert chi[2]/2-chi[1] == F(chi[1]**2, 2)
    assert chi[2]-2*chi[1]+1 == 2


def numerical():
    import numpy as np
    rng = np.random.default_rng(6927261)
    count = 0
    for n, p in ((2, 2), (7, 5), (10, 10), (16, 15), (30, 11)):
        for _ in range(64):
            x = rng.normal(size=(n, p))/np.sqrt(n)
            y, v = np.linalg.eigh(x.T@x)
            z, u = np.linalg.eigh(x[:, :-1]@x[:, :-1].T)
            # Deletion and addition use different eigenbases and weights.
            d = y[-1]-z[-1]
            assert 0 < d < y[-1]-y[-2]
            w = v[-1, :]**2
            down = w[-1]/np.sum(w[:-1]/(z[-1]-y[:-1]))
            h = (u.T@x[:, -1])**2
            up = h[-1]/(1-np.sum(h[:-1]/(y[-1]-z[:-1])))
            np.testing.assert_allclose([down, up], d, rtol=3e-7, atol=2e-10)
            count += 1
    print(f"Deletion and addition equations checked on {count} Gaussian matrices")


if __name__ == "__main__":
    constants()
    square()
    for p in (2, 3, 4, 5):
        for a in range(3 if p <= 3 else 2 if p == 4 else 1):
            gap_integrals(p+2*a+1, p)
    print("Nine rectangular score and radial integrals, square and arcsine checks passed")
