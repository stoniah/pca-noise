"""Finite Wishart evidence for edge-minor.md, using Chiani's integral recurrence.

Needs mpmath. The experiment repeats the full table at two working precisions.
The comparison is a numerical diagnostic, not interval arithmetic.
"""
from functools import lru_cache

from mpmath import mp


def pfaffian(a):
    # All even leading submatrices have positive Pfaffian for these moments.
    # Work in the upper triangle only and consume the input.
    n = len(a)
    out = mp.one
    for k in range(0, n, 2):
        pivot = a[k][k+1]
        if pivot <= 0:
            raise ArithmeticError("nonpositive pivot, increase working precision")
        out *= pivot
        for i in range(k+2, n):
            u, v = a[k][i]/pivot, a[k+1][i]/pivot
            for j in range(i+1, n):
                a[i][j] -= u*a[k+1][j]-v*a[k][j]
    return out


def integral(n, p, x, *, one_weight=0):
    """Unnormalized zero-count mass plus one_weight times one-count mass."""
    # x is the threshold on the original eigenvalue divided by two.
    a = mp.mpf(n-p+1)/2
    shapes = [a+i for i in range(p)]
    gam = [mp.gamma(s) for s in shapes]
    if x == mp.inf:
        marginal = [mp.one]*p
        end = [mp.zero]*p
        lower = [mp.gamma(2*a+k)/2**(2*a+k) for k in range(2*p)]
    else:
        marginal = [mp.gammainc(s, 0, x)/v for s, v in zip(shapes, gam)]
        end = [mp.exp(-x)*x**s/(s*v) for s, v in zip(shapes, gam)]
        lower = [mp.gammainc(2*a+k, 0, 2*x)/2**(2*a+k) for k in range(2*p)]
    size = p+p%2
    z = [[mp.zero]*size for _ in range(size)]
    for i in range(p):
        for j in range(i, p-1):
            cross = 2*lower[i+j]/(gam[i]*gam[j]*shapes[j])
            z[i][j+1] = z[i][j]-marginal[i]*end[j]+cross
        if p % 2:
            z[i][p] = marginal[i]
        if one_weight:
            # One root above the threshold. In the skew integral, the
            # two-region cross term is a wedge of the two marginal vectors.
            for j in range(i+1, p):
                z[i][j] += one_weight*(marginal[i]-marginal[j])
            if p % 2:
                z[i][p] += one_weight*(1-marginal[i])
    return pfaffian(z)


@lru_cache(maxsize=64)
def normalizer(n, p, precision):
    with mp.workprec(precision):
        return integral(n, p, mp.inf)


def cdf(n, p, x):
    # x is in eigenvalue units of G'G (no division by n).
    if x <= 0:
        return mp.zero
    n, p = max(n, p), min(n, p)
    y = integral(n, p, mp.mpf(x)/2)/normalizer(n, p, mp.prec)
    if not 0 <= y <= 1:
        raise ArithmeticError("invalid CDF, increase working precision")
    return y


def threshold(n, p, s):
    u, v = mp.sqrt(n-mp.mpf("0.5")), mp.sqrt(p-mp.mpf("0.5"))
    return (u+v)**2+s*(u+v)*mp.root(1/u+1/v, 3)


def small():
    # For p=2, trace and relative gap are independent under the Laguerre law.
    for n in (2, 3, 5, 9):
        x = mp.mpf(n+2)
        def integrand(t):
            weight = (n-1)*mp.sin(t)**(n-2)*mp.cos(t)
            return weight*mp.gammainc(n, 0, x/(1+mp.cos(t)), regularized=True)
        other = mp.quad(integrand, [0, mp.pi/2])
        assert abs(cdf(n, 2, x)-other) < mp.mpf("1e-35")
    # n=4,p=3. Bottom root and two gaps have density proportional to
    # exp(-3u-2v-w) v w (v+w) in half-root units. Sum exponential phases.
    def phases(rates, x):
        a = mp.matrix(1+len(rates))
        for i, rate in enumerate(rates):
            a[i, i+1], a[i, i] = rate, -rate
        return mp.expm(a*x)[0, len(rates)]
    for x in (1, 4, 8, 12):
        t = mp.mpf(x)/2
        other = (phases([3, 2, 2, 2, 1, 1], t)+2*phases([3, 2, 2, 1, 1, 1], t))/3
        assert abs(cdf(4, 3, x)-other) < mp.mpf("1e-35")


def generate():
    for n, p in ((8, 8), (16, 16), (32, 32), (63, 63), (64, 64),
                 (16, 8), (32, 16), (64, 32), (128, 63), (128, 64)):
        row = []
        for s in (mp.mpf("-1.25"), mp.zero, mp.one):
            x = threshold(n, p, s)
            full = cdf(n, p, x)
            if s == 0:
                row.append(cdf(n, p-1, x)-full)
            row.append(cdf(n, p-1, threshold(n, p-1, s))-full)
        yield n, p, row


if __name__ == "__main__":
    with mp.workdps(110):
        small()
        original = list(generate())
    with mp.workdps(160):
        print("n p     corrected(-1.25)  common(0)    corrected(0)   corrected(1)")
        for (n, p, old), (n1, p1, new) in zip(original, generate(), strict=True):
            assert (n, p) == (n1, p1)
            assert all(abs(u-v) < mp.mpf("1e-28") for u, v in zip(old, new))
            print(n, p, *(f"{float(z):+.8e}" for z in new), flush=True)
