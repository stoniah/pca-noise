"""Exact overlap checks. Call numerical() for Gaussian integrals and scan tests."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, sqrt


def determinant(a):
    rows = [list(row) for row in a]
    value = F(1)
    for i, row in enumerate(rows):
        value *= row[i]
        for other in rows[i+1:]:
            mult = other[i]/row[i]
            for j in range(i+1, len(row)):
                other[j] -= mult*row[j]
    return value


def exact():
    # Build rational unit directions with equal magnitudes on four sites.
    p, k = 6, 4
    a, b = F(1, 5), F(2, 25)

    def perturb(i, u):
        return [[a*((i == r)*u[s]+(i == s)*u[r])+b*u[r]*u[s]
                 for s in range(p)] for r in range(p)]

    u = [F(0)] + [F(1, 2)]*k + [F(0)]
    m = perturb(0, u)
    count = 0
    for j in (0, 1, 5):
        for sites in combinations([l for l in range(p) if l != j], k):
            for signs in product([-1, 1], repeat=k):
                v = [F(0)]*p
                for l, s in zip(sites, signs):
                    v[l] = F(s, 2)
                n = perturb(j, v)
                mat = [[int(r == s)-sum(x*y for x, y in zip(m[r], n[s]))
                        for s in range(p)] for r in range(p)]
                r = sum(x*y for x, y in zip(u, v))
                # det(I-J O J O^T) by trace and determinant.
                xy = v[0]*u[j]
                trace = 2*a*a*(int(j == 0)*r+xy)+2*a*b*r*(v[0]+u[j])+b*b*r*r
                reduced = 1-trace+a**4*(int(j == 0)*r-xy)**2
                assert determinant(mat) == reduced
                if j == 0:
                    assert reduced == (1-a*a*r)**2-b*b*r*r
                count += 1
    print(count, "signed determinants passed")

    tested = 0
    for p in range(3, 10):
        for k in range(1, p):
            first = set(range(1, k+1))
            edges = {frozenset((0, h)) for h in first}
            for center in range(p):
                shared = Counter()
                for leaves in combinations([j for j in range(p) if j != center], k):
                    overlap = len(edges & {frozenset((center, j)) for j in leaves})
                    if center:
                        assert overlap == int(center in first and 0 in leaves)
                    else:
                        assert overlap == len(first.intersection(leaves))
                    shared[len(first.intersection(leaves))] += 1
                    tested += 1
                for z in [F(3, 2), F(4)]:
                    moment = sum(z**i*v for i, v in shared.items())/comb(p-1, k)
                    assert moment <= (1+F(k, p-1)*(z-1))**k
    print(tested, "star overlaps and all support generating bounds passed")


def numerical():
    import numpy as np
    from numpy.polynomial.hermite_e import hermegauss
    from scipy.stats import beta
    from hub import pvalue, reference, scores

    close = np.testing.assert_allclose
    x, w = hermegauss(80)
    w /= w.sum()
    for t in (.05, .25, .6, 1., 1.5, 2.):
        d = np.cosh(t*t)-1

        def f(y):
            return (np.exp(-.5*t*t)*np.cosh(t*y)-1)/sqrt(d)

        close([w @ f(x), w @ f(x)**2], [0., 1.], atol=2e-10)
        for k in (3, 7):
            for j in range(k+1):
                for plus in range(j+1):
                    val = 2*(k-j)*(w @ f(x+t))+plus*(w @ f(x+2*t))+(j-plus)*(w @ f(x))
                    target = (2*k*d+j*d*d+(2*plus-j)*np.sinh(t*t)**2)/sqrt(d)
                    close(val, target, atol=1e-10)
    print("Cosh normalization and 276 tilted overlap means passed")

    def scalar_check(data):
        # Independent loops, raw dot products, unexpanded definitions.
        n, p = data.shape
        q = p-1
        L = np.log(p)
        B = sqrt(2*L)
        grid = [j/L**2 for j in range(int(L**2.5/32)+1)]+[.5, 1.]
        row_max = -np.inf
        pair = 0.
        total = -np.inf
        for i, row in enumerate(data.T):
            vals = sorted([sqrt(n)*abs(row @ col)/sqrt((row @ row)*(col @ col))
                           for j, col in enumerate(data.T) if j != i], reverse=True)
            pair = max(pair, vals[0])
            squares = sum(v*v for v in vals)
            row_max = max(row_max, (squares-q)/sqrt(2*q))
            a = max(1., squares/q)
            total = max(total, q*(a-1-np.log(a))/2-L+.5*np.log(4*np.pi/L))
            for j in range(1, p):
                b = sqrt((2*(j+1)*L+j*np.log(L)+4*np.log(j*L))/(1-1/L))
                total = max(total, B*(sqrt(sum(v*v for v in vals[:j]))-b))
            for j in range(1, int(np.ceil(L))+1):
                z = sqrt(2*j*L/np.ceil(L))
                mu = q*beta.sf(z*z/n, .5, (n-1)/2)
                e = L+4*np.log(L)
                ratio = (sum(a > z for a in vals)-mu)/(sqrt(2*mu*e)+e)
                total = max(total, L*(ratio-1))
            for h in grid:
                y = np.minimum(vals, 8*sqrt(L))
                fvals = ((np.exp(-h*h/2)*np.cosh(h*y)-1)/sqrt(np.cosh(h*h)-1)
                         if h else (y*y-1)/sqrt(2))
                total = max(total, B*(fvals.sum()/sqrt(q)-B-L**(-.25)))
        return [max(total, (pair**2-4*L+np.log(8*np.pi*L))/2), pair, row_max]

    rng = np.random.default_rng(907725)
    for n, p in ((2, 3), (12, 12), (31, 16), (90, 8), (160, 40)):
        for strength in (0., .2, 1., 15.):
            a = rng.normal(size=(n, p))+strength*rng.normal(size=(n, 1))
            expected = scalar_check(a)
            close(scores(a), expected, atol=2e-9)
            perturbed = (a*np.exp(rng.uniform(-50, 50, p))*rng.choice([-1, 1], p))
            close(scores(perturbed[:, rng.permutation(p)]), expected, atol=2e-9)
    data = rng.standard_normal((17, 7))
    ref = reference(17, 7, rng=np.random.default_rng(7), draws=29)
    assert pvalue(data, rng=np.random.default_rng(7), draws=29) == (
        1+sum(ref[:, 0] >= scores(data)[0]))/30
    print("20 direct scan comparisons, scale/sign/permutation invariance and rank passed")


if __name__ == "__main__":
    exact()
