"""Two independent determinant calculations for edge-linear.md."""
from math import factorial
from functools import lru_cache

import numpy as np
from scipy.special import airy, roots_legendre

from wave_test import matrices


@lru_cache(maxsize=32)
def derivatives(s, w):
    # Taylor coefficients of the Airy Hankel kernel in s.
    nodes, weights = roots_legendre(84)
    t = 11*(nodes+1)
    x = s+t[:, None]+t
    a, b, _, _ = airy(x)
    unit = np.sqrt(11*weights)
    coeff = [-w*np.outer(unit, unit)*v/factorial(j)
             for j, v in enumerate([a, b, x*a, a+x*b, 2*b+x*x*a])]
    coeff[0] += np.eye(len(t))

    # M R = M', F' = F tr(R). Recover ordinary derivatives of det(M).
    trace, series = [], []
    f = [np.linalg.det(coeff[0])]
    for j in range(4):
        rhs = (j+1)*coeff[j+1]-sum(coeff[i]@series[j-i] for i in range(1, j+1))
        series.append(np.linalg.solve(coeff[0], rhs))
        trace.append(np.trace(series[j]))
        f.append(sum(f[i]*trace[j-i] for i in range(j+1))/(j+1))
    return [v*factorial(j) for j, v in enumerate(f)]


def prediction(s, t, w):
    f, d1, d2, d3, d4 = derivatives(s, w)
    first = ((1-2*t)*s*s*d1+(t-3)*d2)/5
    second = ((9*t*t+496*t-744)/700+(43*t*t-18*t-8)*s**3/175)*d1
    second += (-2*(4*t*t+26*t-39)*s/175+(2*t-1)**2*s**4/50)*d2
    second += -(t-3)*(2*t-1)*s*s*d3/25+(t-3)**2*d4/50
    return np.array([f, first, second])


def extract(s, t, w, radius):
    # Cauchy extraction on the square root of the augmented determinant.
    # No derivatives of that determinant enter this calculation.
    def expanded(x):
        a, b, _, _ = airy(x)
        v = -((3*t+1)*x*a+(2*t-1)*x*x*b)/5
        u = ((2*t-1)**2*x**5/50+(33*t*t+8*t+9)*x*x/70)*a
        u += ((17*t*t-5*t-3)*x**3/35+(t*t+24*t-36)/140)*b
        return a, v, u, v+2*(1-t)*x*a, u+2*(1-t)*x*(v-t*x*a)

    cache = {}

    def profiles(x):
        if x.shape not in cache:
            cache[x.shape] = x, expanded(x)
        nodes, coeff = cache[x.shape]
        assert np.array_equal(nodes, x)
        a, f1, f2, q1, q2 = coeff
        return w*(a+h*(f1+h*f2)), w*(a+h*(q1+h*q2))

    total = np.zeros(3, complex)
    for h in radius*np.exp(2j*np.pi*np.arange(12)/12):
        det = np.linalg.det(next(matrices(s, profiles)))
        assert det.real > 0
        total += np.sqrt(det)/h**np.arange(3)
    return total/12


def run():
    peak = np.zeros(3)
    count = 0
    for s in (-3, -1, 0, 2):
        for t in (0.25, 0.5, 0.875, 1):
            for w in (-1, -0.75, 0, 0.5, 1):
                expected = prediction(s, t, w)
                for radius in (0.01, 0.02):
                    peak = np.maximum(peak, abs(extract(s, t, w, radius)-expected))
                    count += 1
    print(count, "contour checks. Peak errors by order", *(f"{v:.2g}" for v in peak))
    assert np.all(peak < [1e-10, 1e-9, 1e-8])


def second_root():
    """Compare the second-root CDF from ordered moments at two precisions."""
    from wave_test import mp, reference

    def finite(p, s, dps):
        with mp.workdps(dps):
            return sum(reference(p, p, s))/2

    for s in (-2, 0):
        adj = (prediction(s, 1, 1)+prediction(s, 1, -1))/2
        print("s", s, "limit and corrections", *(f"{v:+.9f}" for v in adj))
        print("size   h^-1 error   h^-2 error   h^-3 error")
        for p in (8, 15, 16, 31, 32, 63, 64):
            low = finite(p, s, 70+p)
            high = finite(p, s, 100+p)
            assert abs(low-high) < 1e-22
            h = (2/(p-.5)**0.5)**(4/3)/4
            residual = float(high)
            errors = []
            for coeff in adj:
                residual = (residual-coeff)/h
                errors.append(residual)
            assert abs(errors[-1]) < 0.4
            print(p, *(f"{v:+.9f}" for v in errors), flush=True)


if __name__ == "__main__":
    run()
    second_root()
