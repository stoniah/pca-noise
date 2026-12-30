"""Exact checks for folded-negative.md and numerical examples."""
from decimal import Decimal
from fractions import Fraction as F
from itertools import product
from math import comb, sqrt
from random import Random

from folded_negative import row


def determinant(mat):
    if not mat:
        return F(1)
    a = [list(map(F, r)) for r in mat]
    val = F(1)
    for i, v in enumerate(a):
        if not v[i]:
            pivot = next((j for j in range(i+1, len(a)) if a[j][i]), None)
            if pivot is None:
                return F(0)
            a[i], a[pivot] = a[pivot], a[i]
            v = a[i]
            val = -val
        val *= v[i]
        for j in range(i+1, len(a)):
            f = a[j][i]/v[i]
            a[j] = [x-f*y for x, y in zip(a[j], v)]
    return val


def raw_kernel(signs, lam):
    # Reciprocal square of a Gaussian product integral in the original coordinates.
    p, m = len(signs[0]), len(signs)
    r = (1-lam)/(p-1)
    prec = [[F((1-m)*(i == j)) for i in range(p)] for j in range(p)]
    den = F(1)
    for s in signs:
        cov = [[(1+r)*(i == j)-r*x*y for j, x in enumerate(s)] for i, y in enumerate(s)]
        den *= determinant(cov)
        for i in range(p):
            for j in range(p):
                prec[i][j] += ((i == j)+r*s[i]*s[j]/lam)/(1+r)
    return den*determinant(prec)


def reduced_kernel(signs, lam):
    p, m = len(signs[0]), len(signs)
    r = (1-lam)/(p-1)
    b = 1-(m-1)*r
    g = [[sum(x*y for x, y in zip(s, t)) for s in signs] for t in signs]
    small = [[lam*b*(i == j)+r*g[i][j] for i in range(m)] for j in range(m)]
    return (1+r)**((m-1)*p-m)*b**(p-m)*determinant(small)


def kernels():
    rng = Random(2471)
    cases = 0
    for p in (5, 6, 9):
        for lam in (F(1, 4), F(2, 3), F(1, 1 << (2*p))):
            a = (1,)*p
            b = (-1,)*2+a[2:]
            c = a[:2]+(-1,)*2+a[4:]
            d = (-1,)*4+a[4:]  # a+d = b+c, all four distinct modulo signs
            for m in (2, 3, 4):
                for ss in ([a]*m, [a]*(m-1)+[b], [a, b, c, d][:m],
                           [tuple(rng.choice((-1, 1)) for _ in a) for _ in range(m)]):
                    assert raw_kernel(ss, lam) == reduced_kernel(ss, lam) > 0
                    cases += 1
            r = (1-lam)/(p-1)
            for k in range(p+1):
                direct = raw_kernel([a, (-1,)*k+a[k:]], lam)
                compact = (1-r*r)**(p-2)*((1-r*r)*lam*(2-lam)+4*r*r*k*(p-k))
                assert direct == compact
                cases += 1
    print(cases, "exact Gaussian determinant and overlap comparisons")


def trace_moments():
    cases = 0
    for p, m in product((3, 4, 5), (2, 3, 4)):
        # Normalize the first column and first row to all plus, by symmetry.
        first = (1,)*p
        choices = [(1,)+s for s in product((-1, 1), repeat=p-1)]
        total = [0]*4
        for others in product(choices, repeat=m-1):
            ss = (first,)+others
            g = [[sum(x*y for x, y in zip(s, t))-p*(i == j)
                  for i, s in enumerate(ss)] for j, t in enumerate(ss)]
            g2 = [[sum(x*y for x, y in zip(s, t)) for t in g] for s in g]
            tr2 = sum(r[i] for i, r in enumerate(g2))
            total[0] += tr2
            total[1] += sum(x*y for s, t in zip(g, g2) for x, y in zip(s, t))
            total[2] += sum(x*x for s in g2 for x in s)
            total[3] += tr2**2
        h = m*(m-1)
        assert [F(a, len(choices)**(m-1)) for a in total] == [
            h*p, h*(m-2)*p, h*((2*m-1)*p*p+((m-2)*(m-3)-2)*p),
            h*((h+4)*p*p-4*p)]
        cases += len(choices)**(m-1)
    print(cases, "sign arrays for four trace identities")


def cancellation():
    # The prefactor log is calculated directly from the three logarithms.
    # Both sides have degree at most four in c for each m.
    for m in (2, 3, 4):
        b, h = m-1, m*(m-1)
        for c in map(F, (0, 1, 2, 3, 4)):
            a = (1-b)*c+b*c*c
            # log(1+c*t), log(1-b*c*t), log(1+a*t-b*c*c*t*t)
            f = [c, -c*c/2, c**3/3]
            g = [-b*c, -(b*c)**2/2, -(b*c)**3/3]
            d = [a, -b*c*c-a*a/2]
            assert -b*f[0]-g[0] == 0
            l1, l2 = [(-b*f[i+1]+m*f[i]-g[i+1]+m*g[i]-m*d[i])/2 for i in range(2)]
            t1 = h*c*c/4
            t2 = h*(-c*c*a/2-(m-2)*c**3/6+(2*m-1)*c**4/8+(h+4)*c**4/32)
            assert l1+t1 == 0
            assert l2+l1*l1/2+t2+l1*t1 == h*c**4/4
    print("Ordinary determinant contribution through p^(-2) checked by interpolation")


def overlap_series():
    # Integrate the Hamming-distance kernel as a series in (1-lambda)^2.
    # From P F^2 = 1, use 2 P F' + P' F = 0 for each reciprocal square root.
    tests = 0
    for p in (3, 4, 5, 6, 9, 15, 23, 41):
        s = F(1, p-1)
        expected = [F(), F(), F(), F(), F()]
        base = [comb(p-2, j)*(-s*s)**j for j in range(p-1)]
        for k in range(p+1):
            quad = [1, 2*s-(p-2*k)**2*s*s, s*s]
            poly = [sum(base[j]*quad[l-j] for j in range(max(l-2, 0), min(l+1, p-1)))
                    for l in range(5)]
            f = [F(1)]
            for j in range(1, 5):
                f.append(-sum((2*j-i)*poly[i]*f[j-i] for i in range(1, j+1))/(2*j))
            if k in (0, p):
                assert f[1] == (1+s)/2
                assert f[2] == (1+s**3)/4+(1+s)**2/8
            for j, v in enumerate(f):
                expected[j] += v*F(comb(p, k), 2**p)
            tests += 1
        assert expected[:4] == [1, 0, comb(p, 2)*s**4, 8*comb(p, 3)*s**6]
        assert expected[4] > 0
    print(tests, "exact overlap series through fourth order")


def examples():
    # Avoid underflow at both extreme parameters.
    for p in (5, 9, 20, 200):
        assert row(p, 1).chi2 == 0 and row(p, 0).chi2.is_infinite()
        for lam in ("0.1", "0.999999999999999999999999999", "1e-500"):
            s = row(p, lam)
            assert 0 < s.pairs < s.chi2 and s.collision > 0
    for p in (128, 256, 512):
        n = p
        s = row(p, (Decimal(n)/(1 << (p-1)))**2)
        assert abs(float(n*s.chi2)-1/sqrt(2)) < 2/p
        assert abs(float(s.chi2-s.collision-s.pairs)) < 5/p**3
    print("Near-identity, singular and crossover checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled")
    kernels()
    trace_moments()
    cancellation()
    overlap_series()
    examples()
