"""An ordinary count polynomial versus five analytic edge corrections."""
from fractions import Fraction
from functools import lru_cache
from math import factorial, prod, sqrt

import numpy as np
from scipy.special import airy, roots_legendre

from check_exterior import corrections
from minor_pfaffian import mp, pfaffian, threshold


def finite(n, p, s, digits):
    # Ordered monomials with a factor z for *each* root above the cut.
    with mp.workdps(digits):
        x = threshold(n, p, s)/2
        a = mp.mpf(n-p+1)/2
        shapes = [a+i for i in range(p)]
        g = [mp.gamma(b) for b in shapes]
        below = [mp.gammainc(b, 0, x)/v for b, v in zip(shapes, g)]
        end = [mp.exp(-x)*x**b/(b*v) for b, v in zip(shapes, g)]
        low = [mp.gammainc(2*a+k, 0, 2*x)/2**(2*a+k) for k in range(2*p)]
        all_moments = [mp.gamma(2*a+k)/2**(2*a+k) for k in range(2*p)]

        def generating(z):
            size = p+p%2
            m = [[mp.zero]*size for _ in range(size)]
            for i in range(p):
                left = full = mp.zero
                for j in range(i, p-1):
                    multiplier = 2/(g[i]*g[j]*shapes[j])
                    left += multiplier*low[i+j]-below[i]*end[j]
                    full += multiplier*all_moments[i+j]
                    cross = below[i]-below[j+1]
                    m[i][j+1] = left+z*cross+z*z*(full-left-cross)
                if p % 2:
                    m[i][p] = below[i]+z*(1-below[i])
            return pfaffian(m)
        norm = generating(mp.one)
        return generating(mp.mpf(3)/5)/norm


@lru_cache(None)
def derivatives(s, w, order, nodes):
    t, b = roots_legendre(nodes)
    x = s+11*(t[:, None]+t+2)
    a, d, _, _ = airy(x)
    waves = [a, d]
    for j in range(2*order-1):
        waves.append(x*waves[j]+j*waves[j-1])
    unit = np.sqrt(11*b)
    m = [-w*np.outer(unit, unit)*v/factorial(j) for j, v in enumerate(waves)]
    m[0] += np.eye(nodes)
    r, trace = [], []
    f = [np.linalg.det(m[0])]
    for j in range(2*order):
        rhs = (j+1)*m[j+1]-sum(m[i]@r[j-i] for i in range(1, j+1))
        r.append(np.linalg.solve(m[0], rhs))
        trace.append(np.trace(r[j]))
        f.append(sum(f[i]*trace[j-i] for i in range(j+1))/(j+1))
    return np.array([v*factorial(j) for j, v in enumerate(f)])


@lru_cache(None)
def grid(t, m):
    return list(corrections(t, m))


def series(n, p, s, nodes, m=5):
    u, v = sqrt(n-.5), sqrt(p-.5)
    tau = 4*u*v/(u+v)**2
    h = (1/u+1/v)**(4/3)/4
    # Ordinary z=3/5 gives w=4/5. Check the original erroneous numerator too.
    z, w = 3/5, 4/5
    positive, negative = derivatives(s, w, m, nodes), derivatives(s, -w, m, nodes)
    mean = (positive+negative)/2
    odd = (negative-positive)/(2*w)
    f = mean+(z-1)*odd
    wrong_limit = mean[0]+z*odd[0]
    # Evaluate the rational operator at the actual shape by interpolation.
    terms = np.zeros(m+1)
    terms[0] = f[0]
    for i in range(m+1):
        weight = prod((m*tau-j)/(i-j) for j in range(m+1) if j != i)
        for j, op in enumerate(grid(Fraction(i, m), m), 1):
            terms[j] += weight*sum(float(c)*s**r*f[k] for (r, k), c in op.items())
    return h, terms, wrong_limit


def tilted(n, p, t, digits):
    # Coefficient extraction from the tilted Laguerre generating function.
    # No Airy kernel or moment determinant is used.
    with mp.workdps(digits):
        eta = mp.mpf(n-p+1)/2
        u, v = mp.sqrt(n-.5), mp.sqrt(p-.5)
        mu, sigma = (u+v)**2, (u+v)*mp.root(1/u+1/v, 3)
        lam = t/sigma
        scale = -(.5+lam)/(.5-lam)
        const = (-1)**(p-1)*mp.power(2, 1-eta)*mp.gamma(mp.mpf(p+1)/2)/mp.gamma(mp.mpf(n)/2)
        const *= mp.exp(-mu*lam)*mp.gamma(eta)/(.5-lam)**eta
        b = 4*mp.gamma(mp.mpf(p+1)/2)*mp.gamma(mp.mpf(n+1)/2)
        b /= mp.gamma(mp.mpf(p)/2)*mp.gamma(mp.mpf(n)/2)
        first = moment = mp.zero
        for j in range(p):
            x = mp.rf(eta, p-1-j)*mp.rf(eta, j)*scale**j/(mp.factorial(p-1-j)*mp.factorial(j))
            first += x
            moment += x*((eta+j)/(.5-lam)+j/(.5+lam))
        return const*first, const*((1-4*lam**2)*moment-(n+p-1)*first)/b


def tilt_check():
    from check_exterior import wave
    for p in (15, 16, 31, 32, 63, 64, 127, 128):
        n = 4*p
        origin = tilted(n, p, 0, 100+p)
        assert max(abs(x-y) for x, y in zip(origin, (2*(p % 2), 2*(1-p % 2)))) < 1e-30
        actual = tilted(n, p, .5, 100+p)
        high = tilted(n, p, .5, 150+p)
        assert max(abs(x-y) for x, y in zip(actual, high)) < 1e-30
        u, v = sqrt(n-.5), sqrt(p-.5)
        h = (1/u+1/v)**(4/3)/4
        tau = Fraction.from_float(4*u*v/(u+v)**2)
        f, q, _ = wave(tau, 5)

        def predict(data):
            return np.exp(1/24)*sum(h**j*sum(float(x)*(-.5)**i for i, x in poly.items())
                                    for j, poly in enumerate(data))

        err = max(abs(float(x)-predict(data)) for x, data in zip(high, (f, q)))
        assert err < (1e-3 if p < 31 else 2e-5 if p < 63 else 2e-8)
        print("tilted", n, p, f"{err:.4g}")


def run():
    tilt_check()
    for s in (-1, 0):
        print("s", s, "dimensions, signed errors after orders zero through five")
        for p in (8, 15, 16, 31, 32, 63, 64):
            n = 2*p
            first = finite(n, p, s, 90+p)
            second = finite(n, p, s, 135+p)
            assert abs(first-second) < 1e-22
            h, terms, wrong = series(n, p, s, 84)
            _, other, _ = series(n, p, s, 116)
            diff = max(abs(terms-other))
            values = np.cumsum(terms*h**np.arange(len(terms)))
            errors = float(second)-values
            assert diff < 1e-8 and abs(errors[5]) < 1e-6
            assert abs(float(second)-wrong) > .15
            print(n, p, *(f"{v:+.4g}" for v in errors), f"check={diff:.3g}", flush=True)


if __name__ == "__main__":
    run()
