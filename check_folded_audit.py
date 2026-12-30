"""Finite rational checks for folded-audit.md and product-risk.md."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, prod

from check_folded_negative import determinant


def expansion(mu, cov):
    """Derivatives at zero of exp(t'mu + t'cov t / 2), in two variables."""
    @lru_cache(None)
    def moment(j, k):
        if j + k == 0:
            return F(1)
        if j:
            value = mu[0] * moment(j - 1, k)
            if j > 1:
                value += (j - 1) * cov[0][0] * moment(j - 2, k)
            if k:
                value += k * cov[0][1] * moment(j - 1, k - 1)
            return value
        value = mu[1] * moment(0, k - 1)
        if k > 1:
            value += (k - 1) * cov[1][1] * moment(0, k - 2)
        return value

    return moment


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def anchor_check():
    """Two weak columns, two anchors. Compare before averaging anchor signs."""
    cases = 0
    for corr in [F(0), F(1, 23), F(-3, 5)]:
        inv = [[F(1), -corr], [-corr, F(1)]]
        inv = [[s / (1 - corr**2) for s in row] for row in inv]
        for load in [((0, 0), (1, -3)), ((3, 1), (-3, -1)), ((1, 5), (1, -2))]:
            # Pure anchors X_B, weak signals w_j X_B plus independent noise.
            w = [[F(s, 32) for s in row] for row in load]
            cross = [[a + corr*b, b + corr*a] for a, b in w]
            edge = dot(cross[0], w[1])
            variances = [dot(x, y) for x, y in zip(cross, w)]
            for x in product([F(-4, 3), F(0), F(2, 5)], repeat=2):
                direct = expansion([dot(v, x) for v in w],
                                   [[-variances[0], 0], [0, -variances[1]]])
                spatial = expansion([dot(v, x) for v in inv],
                                    [[-s for s in row] for row in inv])

                @lru_cache(None)
                def operator(j, k, a, b):
                    if j + k == 0:
                        return spatial(a, b)
                    u, v = cross[0 if j else 1]
                    jj, kk = (j - 1, k) if j else (0, k - 1)
                    value = (u * operator(jj, kk, a + 1, b)
                             + v * operator(jj, kk, a, b + 1))
                    if j and k:
                        value += k * edge * operator(j - 1, k - 1, a, b)
                    return value

                for j in range(0, 16, 2):
                    for k in range(0, 16 - j, 2):
                        assert direct(j, k) == operator(j, k, 0, 0)
                        cases += 1
                operator.cache_clear()
    return cases


def choose(z, k):
    return prod(z - i for i in range(k)) / F(factorial(k))


def power_term(c, z, k):
    """Coefficient of u^k in (1+c_1 u+c_2 u^2+...)^z."""
    partial = [F(1)] + [F(0)]*k
    answer = partial[k]
    for j in range(1, k + 1):
        partial = [sum(c[l] * partial[i-l] for l in range(1, i+1))
                   for i in range(k+1)]
        answer += choose(z, j)*partial[k]
    return answer


def pair_transform(z):
    """Integrate cosh(.)^z termwise against the changed radial precision."""
    cosh = [F(1, factorial(2*k)) for k in range(5)]
    psi = []
    for k in range(5):
        val = 0
        for j in range(k + 1):
            m = prod(range(1, 2*j, 2))
            radial = sum(choose(1-z/2, i)*(-1)**i * choose(-2*j-1, k-j-i)
                         * (z-1)**(k-j-i) for i in range(k-j+1))
            val += power_term(cosh, z, j) * m**2 * radial
        psi.append(val)
    assert psi[:2] == [1, 0]
    return psi[2], psi[3], psi[4] - psi[2]**2/2


def transform_check():
    # Interpolate polynomials of degree at most eight using rational u=it.
    for j in range(-4, 5):
        u = F(j, 5)
        z = F(1, 2) + u
        b = F(1, 4) - u**2
        coeff = [sum(choose(z, i)*choose(1-z, k-i)*(-1)**(k-i)
                     for i in range(k+1)) for k in range(4)]
        assert coeff == [1, 2*u, -2*b, -4*b*u/3]
        assert pair_transform(z) == (-b/2, b*(2-4*u/3),
                                     b*(-F(499, 16)-F(37, 4)*u*u+F(69, 2)*u))
    # Gaussian integration of the real quartic and squared cubic terms.
    assert F(499, 16)+F(8, 9)/4 == F(4523, 144)
    assert -F(37, 4)+F(8, 9)*3 == -F(79, 12)


def boundary_check():
    # Equal-risk ties at even sample counts, including fair and singular coins.
    for p in (F(1, 2), F(3, 5), F(7, 9), F(1)):
        def tv(n):
            return 1 - sum(comb(n, k)*min(p**k*(1-p)**(n-k), (1-p)**k*p**(n-k))
                           for k in range(n+1))
        for m in range(1, 22):
            assert tv(2*m) == tv(2*m-1)


def rank_check():
    # Identify column opposites. Count ordered arrays by their exact support.
    alphabet = [(1,) + t for t in product((-1, 1), repeat=3)]
    supports = [0]*9
    for k in range(1, 9):
        for cols in combinations(alphabet, k):
            rows = list(zip(*cols))
            if len({tuple(t[0]*x for x in t) for t in rows}) < 4:
                continue
            gram = [[dot(x, y) for x in rows] for y in rows]
            if determinant(gram) == 0:
                supports[k] += 1
    assert supports == [0, 0, 0, 8, 0, 0, 0, 0, 0]
    for p in range(1, 65):
        arrays = 2**p * sum(cnt * sum((-1)**(k-j)*comb(k, j)*j**p
                                      for j in range(k+1))
                             for k, cnt in enumerate(supports))
        assert arrays == 8*(6**p - 3*4**p + 3*2**p)


if __name__ == "__main__":
    count = anchor_check()
    transform_check()
    boundary_check()
    rank_check()
    print(f"Folded likelihood: {count} anchor derivatives, 9 transform nodes, 84 tie identities")
    print("Four signed rows: 255 nonempty supports, 64 array counts")
