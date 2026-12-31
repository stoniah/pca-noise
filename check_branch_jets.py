"""Rational controls for branch-jets.md, using only the standard library."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, prod

from check_exterior import wave


def fall(x, d):
    return prod(x-i for i in range(d))


def endpoint(limit=50):
    # For each point mass compare signed products with binomial derivatives.
    cases = 0
    for k in range(limit+1):
        a = [Q(1)]
        for i in range(1, k+1):
            a = [x+(-1)**i*y for x, y in zip(a+[0], [0]+a)]
        for r, v in enumerate(a):
            b = (-1)**((r+1)//2)*comb(k//2, r//2)
            assert v == b*(k % 2 if r % 2 else 1)
        for q in range(1, 7):
            # Coefficient in G(+sqrt xi) after q ordinary derivatives.
            odd = {r: v*fall(Q(r, 2), q) for r, v in enumerate(a) if r % 2 and v}
            assert all(odd[r] for r in odd)
            assert {r for r in odd if r < 2*q} == (
                set(range(1, min(2*q, k+1), 2)) if k % 2 else set())
            # E1 at thinning u uses w^2=u(2-u), odd factor u.
            terms = []
            for r, v in enumerate(a):
                m, i = r//2, q-(r+1)//2
                terms.append(v*comb(m, i)*2**(m-i)*(-1)**i if 0 <= i <= m else 0)
            assert sum(terms)*factorial(q) == (-1)**q*fall(k, q)
            even = a[2*q] if 2*q < len(a) else 0
            assert even*factorial(q) == (-1)**q*fall(k//2, q)
            cases += 1
    return cases


def ordinary(limit=24):
    # At t=0, 1, an interior point and a point off the real interval.
    # The pth multiplier at t+u is computed by polynomial multiplication.
    tested = 0
    for t in (Q(0), Q(1), Q(3, 5), Q(-7, 3)):
        for beta in (1, 4):
            for k in range(limit+1):
                # Signed series for a point mass at k, by binomial expansion.
                cols = [[Q(1)]]
                for p in range(1, k+1):
                    if beta == 4:
                        poly = [t, Q(1)] if p % 2 == 0 else [Q(0)]
                        base = cols[p-2] if p % 2 == 0 else cols[0]
                    else:
                        poly = [t, Q(1)] if p % 2 else [2-t, Q(-1)]
                        base = cols[p-1]
                    cols.append([sum(x*base[i-j] for j, x in enumerate(poly)
                                     if 0 <= i-j < len(base))
                                 for i in range(len(base)+len(poly)-1)])
                coeff = [(-1)**((p+1)//2)*comb(k//2, p//2)*(k % 2 if p % 2 else 1)
                         for p in range(k+1)]
                for q in range(7):
                    col = [v[q] if q < len(v) else Q(0) for v in cols]
                    if q and q*(1 if beta == 1 else 2) <= k:
                        i = q if beta == 1 else 2*q
                        assert not any(col[:i]) and col[i] == ((-1)**(q//2) if beta == 1 else 1)
                    a = k if beta == 1 else k//2
                    assert sum(x*y for x, y in zip(col, coeff)) == (
                        (-1)**q*comb(a, q)*(1-t)**(a-q) if q <= a else 0)
                    tested += 1
    return tested


def expected(j, tau, p):
    if tau != Q(1, 2):
        return 5*j, ((2*tau-1)*p/5)**j/factorial(j)
    r = j//2
    c = Q(p, 28)**r/factorial(r)
    if j % 2:
        return 7*r+2, -c*(Q(p*p, 2)+Q(7*r, 9))
    return 7*r, c


def pair_table(f, b, points, order):
    # Direct contour substitution. Keep the denominators at every order.
    def values(polys, z):
        return [sum(c*(-z)**k for k, c in layer.items()) for layer in polys]

    u = [values(f, z) for z in points]
    v = [values(b, z) for z in points]
    n = len(points)
    table = {}
    for i, j in combinations(range(n), 2):
        x, y = points[i], points[j]
        table[i, j] = [sum(y*v[i][r]*u[j][l-r]-x*u[i][r]*v[j][l-r]
                           for r in range(l+1))/(x+y) for l in range(order+1)]
    if n % 2:
        for i in range(n):
            table[i, n] = u[i]
    return table


def ratio(f, b, points, order):
    table = pair_table(f, b, points, order)

    @lru_cache(None)
    def pf(ids):
        if not ids:
            return [Q(1)]+[Q(0)]*order
        out = [Q(0)]*(order+1)
        for j in range(1, len(ids)):
            a = table[ids[0], ids[j]]
            c = pf(ids[1:j]+ids[j+1:])
            for r in range(order+1):
                out[r] += (-1)**(j+1)*sum(a[i]*c[r-i] for i in range(r+1))
        return out

    ans = pf(tuple(range(len(points)+len(points) % 2)))
    delta = prod(Q(y-x, y+x) for x, y in combinations(points, 2))
    assert ans[0] == delta
    return [v/delta for v in ans]


def layers(tau, p, order):
    f, b, g = wave(tau, order)
    assert g[0] == 1
    # The input degrees alone bound the quotient by 5*j. At equally
    # translated nodes its highest coefficient evaluates the top form
    # on the diagonal. Recover all degrees by exact forward differences.
    assert all(max([0]+list(row)) <= 5*j for rows in (f, b) for j, row in enumerate(rows))
    table = [ratio(f, b, [i*i+t for i in range(1, p+1)], order)
             for t in range(5*order+2)]
    for j in range(1, order+1):
        col = [row[j] for row in table]
        degree, leading = expected(j, tau, p)
        assert leading != 0
        for _ in range(degree):
            col = [y-x for x, y in zip(col, col[1:])]
        assert all(x == factorial(degree)*leading for x in col), (j, tau, p)
    return order


def operators(order):
    from check_contour import contour
    tested = 0
    for tau in (Q(0), Q(1, 2), Q(1)):
        for j, op in enumerate(contour(tau, order), 1):
            for p in range(1, 15):
                degree, leading = expected(j, tau, p)
                assert max(2*r+k for r, k in op) == degree
                assert sum(v*(-p)**k for (r, k), v in op.items()
                           if 2*r+k == degree) == leading
                tested += 1
    return tested


def split_check():
    # Keep an adversarial sign test on the first-order Schur Pfaffian.
    # Omitting the odd border term or reversing the q/f split must fail.
    bad = 0
    f, b, _ = wave(Q(1, 2), 1)
    for p in range(1, 9):
        z = [i*(i+2) for i in range(1, p+1)]
        target = -Q(sum(z)**2, 2)
        assert ratio(f, b, z, 1)[1] == target
        assert ratio(b, f, z, 1)[1] != target
        bad += 1
        if p % 2:
            # Pfaffian expanded along the last column. Set it constant.
            truncated = 0
            for i, x in enumerate(z):
                rest = z[:i]+z[i+1:]
                value = ratio(f, b, rest, 1)[1]
                minor = prod(Q(v-u, v+u) for u, v in combinations(rest, 2))
                truncated += (-1)**i*minor*value
            delta = prod(Q(v-u, v+u) for u, v in combinations(z, 2))
            assert truncated/delta != target
            bad += 1
    return bad


def run():
    count = endpoint()
    tests = sum(layers(t, p, 5) for t in (Q(0), Q(1, 2), Q(1))
                for p in range(1, 7))
    print(f"Branch jets: {count} endpoint and {ordinary()} thinning cases, {tests} raw Pfaffian layers,"
          f" {operators(4)} operator values, {split_check()} negative controls")


if __name__ == "__main__":
    run()
