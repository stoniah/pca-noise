"""Exact controls for exterior-bracket.md. Spatial basis 1,x,... on [s,1]."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import prod

from check_certificate import solve
from check_exterior import combine, product, wave
from check_ordered import border, mm, pfaffians
from check_pulled import coordinate
from check_restoration import direct, restore, turned
from check_transport import check as transport_check


@lru_cache(None)
def ordered(ids):
    """Polynomial for the ordered integral of det[x_j**i] with rows i in ids."""
    if not ids:
        return (Q(1),)
    # Differentiate at the last (smallest) site. Recover the constant at s=1.
    out = [Q(0)]*(sum(ids)+len(ids)+1)
    for k, i in enumerate(ids):
        sign = (-1)**(k+len(ids))
        for d, c in enumerate(ordered(ids[:k]+ids[k+1:])):
            out[d+i+1] += sign*c/(d+i+1)
    out[0] = -sum(out)
    return tuple(out)


def evaluate(ids, s, diff):
    p = ordered(ids)
    if diff:
        return sum(d*c*s**(d-1) for d, c in enumerate(p) if d)
    return sum(c*s**d for d, c in enumerate(p))


def det(rows):
    if not rows:
        return 1
    return sum((-1)**i*x*det([row[:i]+row[i+1:] for row in rows[1:]])
               for i, x in enumerate(rows[0]) if x)


def swap_sign(ids):
    return (-1)**sum(a > b for a, b in combinations(ids, 2))


def subsets(n):
    for k in range(0, n+1, 2):
        yield from combinations(range(n), k)


def moments(s, n):
    def m(i):
        return (1-s**(i+1))/(i+1)
    h = [[(m(i+j+1)-s**(j+1)*m(i))/(j+1) for j in range(n)] for i in range(n)]
    a = [m(i) for i in range(n)]
    j = border([[v-h[l][i] for l, v in enumerate(row)] for i, row in enumerate(h)], a)
    return a, h, j


def augmented(c, a, h):
    # Direct restriction of (3) to the monomial span and the scalar axis.
    r = [row[:-1] for row in c[:-1]]
    k = [row[-1] for row in c[:-1]]
    z = [row+[v] for row, v in zip(h, a)]
    u = mm(r, z)
    b = mm([k], z)[0]
    n = len(a)
    out = [[int(i == j)-2*row[j]+k[i]*a[j] for j in range(n)]+[-2*row[n]]
           for i, row in enumerate(u)]
    return det(out+[[x/2+b[j] for j, x in enumerate(a)]+[1+b[n]]])


def pairing(c, j):
    p, q = pfaffians(c), pfaffians(j)
    return sum(p(ids)*q(ids) for ids in subsets(len(j)))


def plus_wedge(c, u, v, t):
    return [[x+t*(u[i]*v[j]-u[j]*v[i]) for j, x in enumerate(row)]
            for i, row in enumerate(c)]


def inner(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def contract(c, u):
    return [inner(u, v) for v in zip(*c)]


def test(s, c):
    n = len(c)-1  # star is last
    a, h, j = moments(s, n)
    eps, mu = [s**i for i in range(n)]+[0], a+[-1]
    row, col = contract(c, eps), contract(c, mu)
    scalar = inner(mu, row)
    pf = pfaffians(c)
    weights = [(ids, pf(ids)) for ids in subsets(n+1) if pf(ids)]

    def integral(insert=(), diff=False):
        if len(insert) != len(set(insert)):
            return 0
        total = 0
        for ids, coef in weights:
            if set(ids).intersection(insert):
                continue
            order = ids+insert
            powers = tuple(sorted(i for i in order if i != n))
            total += coef*swap_sign(order)*evaluate(powers, s, diff)
        return total

    f, d = integral(), integral(diff=True)
    assert f == pairing(c, j)
    assert f*f == augmented(c, a, h)
    for t in (Q(1), Q(-2, 3)):
        assert pairing(c, plus_wedge(j, eps, mu, t)) == f+t*d
        assert pairing(plus_wedge(c, col, row, t), j) == (1-t*scalar)*f+t*d

    def change_j(v):
        return pairing(c, plus_wedge(j, eps, v, 1))-f

    # A missing scalar, a flipped scalar site, or interchanged contraction order.
    miss = [change_j(a+[0]) != d, change_j(a+[1]) != d,
            scalar*f+pairing(plus_wedge(c, row, col, 1), j)-f != d]
    touched = drifts = 0
    for p in subsets(n+1):
        dp = integral(p, True)
        value = scalar*integral(p)
        for i, k in combinations(range(n+1), 2):
            value += (col[i]*row[k]-row[i]*col[k])*integral((i, k)+p)
        for i, v in enumerate(p):
            rest = p[:i]+p[i+1:]
            for l in range(n+1):
                value += (-1)**i*(eps[v]*col[l]-mu[v]*row[l])*integral((l,)+rest)
            for k, z in enumerate(rest):
                value += (-1)**(i+k)*eps[v]*mu[z]*integral(rest[:k]+rest[k+1:])
        assert value == dp
        touched += 1
        # Apply X=x^r(1-x) directly to every spatial slot. Keep new powers.
        for r in range(4):
            total = 0
            for ids, coef in weights:
                order = ids+p
                if len(order) != len(set(order)):
                    continue
                for l, i in enumerate(order):
                    if i == n:
                        continue
                    for power, b in ((i+r-1, i+r), (i+r, -i-r-1)):
                        if not b:
                            continue
                        moved = list(order)
                        moved[l] = power
                        if n in order:
                            moved[order.index(n)] = n+r+1
                        if len(moved) != len(set(moved)):
                            continue
                        spatial = tuple(sorted(x for x in moved if x != n+r+1))
                        total += coef*b*swap_sign(tuple(moved))*evaluate(spatial, s, False)
            assert total == s**r*(1-s)*dp
            drifts += 1
    return touched, drifts, miss, (f, d)


@lru_cache(None)
def layers(tau, n):
    phi = coordinate(tau, n)[0]
    f, q, _ = wave(tau, n)
    skew = transport_check(phi, q, f, normalized=True)
    exp = [{(): Q(1)}]
    for j in range(1, n+1):
        exp.append(combine(*((Q(k, j), product(skew[k], exp[j-k])) for k in range(1, j+1))))
    ops = [{(0, 0): Q(1)}]
    for layer in exp[1:]:
        ops.append(combine(*((c, solve(word)[1]) for word, c in layer.items())))
    return exp, ops, restore(phi, ops)


def interpolate(tau, n):
    output = [[table[0]] for table in layers(Q(0), n)]
    for j in range(1, n+1):
        nodes = [Q(i, j) for i in range(j+1)]
        for k, table in enumerate(output):
            table.append(combine(*(
                (prod((tau-y)/(x-y) for y in nodes if y != x), layers(x, n)[k][j])
                for x in nodes)))
    return output


def shapes(order=4):
    for tau in (Q(1, 2), Q(5, 11), Q(-2, 3)):
        exp, ops, rows = interpolate(tau, order)
        assert (exp, ops, rows) == layers(tau, order)
        phi, others = turned(tau, order)
        assert others == ops and direct(phi, others) == rows
    print(f"Interpolation and reversion through {order} passed at three rational shapes")


def run():
    shapes()
    count = mixed = fields = 0
    wrong = [0]*3
    for n in range(1, 6):
        for seed in range(2):
            c = [[Q((j-i)*(((i+1)*(j+1)+seed*(i+j+2)) % 7-3), 5)
                  for j in range(n+1)] for i in range(n+1)]
            for s in (Q(0), Q(1, 3), Q(4, 5)):
                k, g, miss, _ = test(s, c)
                count += 1
                mixed += k
                fields += g
                wrong = [u+v for u, v in zip(wrong, miss)]
    # At a genuine zero the derivative cannot be recovered by dividing by f.
    assert test(Q(1, 2), [[0, -2], [2, 0]])[-1] == (0, 2)
    assert wrong == [29, 29, 30]
    print(f"{count} skew arrays and cuts, {mixed} insertions, {fields} drifts, "
          f"defects {wrong}, and an exact simple zero")


if __name__ == "__main__":
    run()
