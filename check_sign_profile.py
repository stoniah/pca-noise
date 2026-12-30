"""Rational stress tests for the moving-cut and normalization arguments."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import prod
from random import Random

from check_global import det
from check_ordered import mm, pfaffians, transpose


def subsets(indices):
    for k in range(len(indices)+1):
        yield from combinations(indices, k)


def contraction(d, rng):
    # Allow eigenvalues one (including multiplicities) and nonsymmetric updates.
    ids = tuple(range(d))
    diag = [rng.choice([0, Q(1, 7), Q(3, 5), 1]) for _ in ids]
    diag[-1] = 1
    t = [[Q(rng.randrange(-9, 10), 8) for j in ids] for i in ids]
    actual = det([[x+(1-diag[i])*(i == j) for j, x in enumerate(row)]
                  for i, row in enumerate(t)])
    total = 0
    for keep in subsets(ids):
        a = det([[t[i][j] for j in keep] for i in keep])
        total += a*prod(1-diag[i] for i in ids if i not in keep)
    assert total == actual


@lru_cache(None)
def ordered(ids):
    # Integral of det[x_j**i] for x_1>...>x_k in (0,1).
    if not ids:
        return Q(1)
    return sum((-1)**j*ordered(ids[:j]+ids[j+1:]) for j in range(len(ids)))/(sum(ids)+len(ids))


def shear(d, rng):
    # Arbitrary skew coefficients, including data that do not solve the wave ODE.
    ids = tuple(range(d))
    r = [[Q(rng.randrange(-7, 8), 3) for _ in ids] for _ in ids]
    a = [[r[i][j]-r[j][i] for j in ids] for i in ids]
    c = [Q(rng.randrange(-7, 8), 4) for _ in ids]
    pf = pfaffians([a[i]+[-c[i]] for i in ids]+[c+[0]])
    val = sum(ordered(t)*pf(t+(d,)*(len(t) % 2)) for t in subsets(ids))
    # m_i = integral b_i, H_ij = integral (T b_i) b_j.
    m = [Q(1, i+1) for i in ids]
    h = [[Q(1, (j+1)*(i+j+2)) for j in ids] for i in ids]
    ah = mm(a, h)
    am = mm(a, transpose([m]))
    ch = mm([c], h)[0]
    mat = [[(i == j)-2*ah[i][j]-c[i]*m[j] for j in ids]+[-2*am[i][0]] for i in ids]
    mat.append([m[i]/2-ch[i] for i in ids]+[1-sum(x*y for x, y in zip(c, m))])
    assert val**2 == det(mat)
    return val < 0


def interpolation():
    # Blocks s=n^-u, t=n^-v. Exponents are decay powers.
    third = Q(1, 3)
    half = Q(1, 2)
    smallest = [3, 3]
    for i, j in product(range(81), repeat=2):
        u, v = Q(i, 120), Q(j, 120)
        k = max(half-(u+v)/2, (u+v)/4)
        cost = 1+(u+v)/4+k
        assert k >= Q(1, 6) and cost >= 1+third
        smallest = [min(smallest[0], k), min(smallest[1], cost)]
    assert smallest == [Q(1, 6), Q(4, 3)]
    for j in (20, 50, 100, 500, 1000):
        eps = Q(1, j)
        eta, rho, delta = eps/1000, eps/12, eps/6
        order = 12*j
        assert 3*eta < rho < delta
        assert 18*eta+rho < eps
        assert order*(delta-rho)-rho > 2*third
        assert 3*delta < eps
    # Compare the identity-population critical point with the radial coefficient.
    for t in (Q(1, 10), Q(1, 2), Q(1), Q(3, 2), Q(10)):
        g, b = t*t, (1+t)**2
        v = -t/(1+t)
        edge = -1/v+1/(g*(1+v))
        assert 1/v**2 == 1/(g*(1+v)**2)
        assert edge*g == b
        assert -2*g*edge*(1+edge*v) == 2*b/t


def run():
    rng = Random(52375)
    negatives = 0
    for d in range(1, 9):
        for _ in range(10):
            contraction(d, rng)
            negatives += shear(d, rng)
    assert 0 < negatives < 80
    print(f"80 principal-minor and 80 ordered skew checks ({negatives} negative) passed")
    interpolation()
    print("6561 block powers, bandwidth margins and five radial coefficients passed")


if __name__ == "__main__":
    run()
