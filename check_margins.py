"""Independent checks for edge-margins.md. Default tests use exact rationals."""

from fractions import Fraction as Q
from itertools import product
from math import factorial, prod


def rising(a, k):
    return prod((a + i for i in range(k)), start=Q(1))


def powers(n, x, m):
    """Expected sum of m-th powers after rotation, via one scalar projection."""
    p = len(x)
    a, b = Q(n, 2), Q(1, 2)
    terms = [Q(1)] + [Q(0)] * m
    for z in x:
        # Even moments of o_j and of the first component of u_j.
        poly = [z**i * rising(b, i)**2 / (factorial(2*i) * rising(a, i))
                for i in range(m + 1)]
        terms = [sum(terms[k-i] * poly[i] for i in range(k + 1))
                 for k in range(m + 1)]
    return (p * factorial(2*m) * terms[m] * rising(a, m)
            / (rising(b, m) * rising(Q(p, 2), m)))


def exact():
    cases = 0
    for n, p in product((2, 3, 5, 11, 40), (3, 4, 7, 17, 40)):
        a = Q(n, 2)
        r2 = Q(2*(n-1), n*(p+2))
        r3 = Q(8*(n-1)*(n-2), n*n*(p+2)*(p+4))
        for triple in [(1, 1, -2), (-4, 7, -3), (0, 1, -1)]:
            x = triple + (0,)*(p-3)
            assert powers(n, x, 1) == 0
            assert powers(n, x, 2) == r2 * sum(z*z for z in x)
            assert powers(n, x, 3) == r3 * sum(z**3 for z in x)
            cases += 1
        e2 = p*rising(a, 2)/rising(p*a, 2)
        e22 = p*(rising(a, 4)+(p-1)*rising(a, 2)**2)/rising(p*a, 4)
        var = 2*a*(a+1)*(p-1)/((p*a+1)**2*(p*a+2)*(p*a+3))
        assert e22-e2**2 == var
        mu = Q(n+p+1, n*p+2)
        assert Q(1, n) + Q(n-1, n)*e2 == mu
        # Independently integrate H^2 given lengths. Different squared
        # overlaps have zero covariance, including pairs sharing one index.
        var_h = Q(n-1, n)**2 * var + (
            2*p*(p-1)*rising(a, 2)**2/rising(p*a, 4)
            * (Q(3, n*(n+2))-Q(1, n*n)))
        assert var_h*r2 == Q(n-1, n)**2*var
        tr3 = p*(rising(a, 3)+3*(p-1)*rising(a, 2)*a/n
                 +(p-1)*(p-2)*a**3/n**2)/rising(p*a, 3)
        assert 4*(n*p+2)*var_h == 16*(tr3-mu**2-var_h)
    print(f"Margins: {cases} scalar projection checks, 25 variance and Laplacian checks")


def numerical():
    """Probe the top eigenvalue identity directly, using independent batches."""
    import numpy as np

    rng = np.random.default_rng(76382)
    for n, p in [(4, 9), (8, 8), (10, 5)]:
        a, b = n/2, (1+(p/n)**0.5)**2
        h = b**(2/3)*(p/n)**(-1/6)*n**(-2/3)
        v = 2*a*(a+1)*(p-1)/((p*a+1)**2*(p*a+2)*(p*a+3))
        tau = (1-1/n)*(v*n*(p+2)/(2*(n-1)))**0.5
        means = []
        for _ in range(100):
            x = rng.normal(size=(500, n, p))
            x /= np.linalg.norm(x, axis=(1, 2), keepdims=True)
            gram = x.transpose(0, 2, 1) @ x
            purity = np.sum(gram**2, axis=(1, 2))
            top = p*np.linalg.eigvalsh(gram)[:, -1]
            y = (top-b)/h
            left = (purity-(n+p+1)/(n*p+2))*np.tanh(y)/tau
            right = (2*top*(top-p*purity)*(1-np.tanh(y)**2)
                     / (p*(n*p+2)*tau*h))
            means.append([left.mean(), right.mean()])
        delta = np.subtract(*np.transpose(means))
        se = delta.std(ddof=1)/len(delta)**0.5
        print(n, p, "IBP means", np.mean(means, axis=0),
              "difference in SE", round(delta.mean()/se, 3))
        assert abs(delta.mean()) < 6*se


if __name__ == "__main__":
    exact()
