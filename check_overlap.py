"""Exact checks for the projected cross-product variance note, Python 3.11."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import erf, exp, fsum, isqrt, pi, prod, sqrt


def mul(x, y):
    return [[sum(a*b for a, b in zip(row, col)) for col in zip(*y)] for row in x]


def transpose(x):
    return list(zip(*x))


def norm2(x):
    return sum(a*a for row in x for a in row)


def trace(x):
    return sum(row[i] for i, row in enumerate(x))


def det(x):
    if len(x) == 1:
        return x[0][0]
    return sum((-1)**i * a * det([row[:i]+row[i+1:] for row in x[1:]])
               for i, a in enumerate(x[0]))


def signs(s, canonical):
    indexes = [(i, j) for i in range(s) for j in range(s)
               if not canonical or (i > 0 and j > 0)]
    for bits in product((1, -1), repeat=len(indexes)):
        a = [[1]*s for _ in range(s)]
        for (i, j), val in zip(indexes, bits):
            a[i][j] = val
        yield a


def check_mixture(s):
    # Simultaneous signed row and column switches normalize X, preserving
    # determinants and traces, and leave the other sign matrix Y uniform.
    # Work with integer products, restoring powers of delta/s in the bounds.
    sums = [0]*5
    histogram = Counter()
    for x in signs(s, True):
        for y in signs(s, False):
            a = mul(x, transpose(y))
            b = mul(transpose(x), y)
            a2, b2 = mul(a, a), mul(b, b)
            t = trace(a) + trace(b)
            sums[0] += t
            sums[1] += t*t
            sums[2] += trace(a2) + trace(b2)
            sums[3] += norm2(a) + norm2(b)
            sums[4] += norm2(a2) + norm2(b2)
            # delta=1/4. Both blocks have the same characteristic polynomial.
            scale = 16*s*s
            def shifted(block):
                return [[scale*(i == j) - val for j, val in enumerate(row)]
                        for i, row in enumerate(block)]
            d = det(shifted(a))
            assert d == det(shifted(b)) and d > 0
            histogram[d] += 1
    count = sum(histogram.values())
    assert sums[:4] == [0, 4*s*s*count, 2*s*s*count, 2*s**3*count]
    assert sums[4] <= 8*s**5*count
    chi = sum(n*Q(scale**s, d)**2 for d, n in histogram.items()) / count - 1
    assert 0 < chi <= Q(16, 256*s*s)
    print(f"s={s}, {count} representative pairs, one-block chi-square {float(chi):.9f}")


def check_frame(s):
    # V = sqrt(2s) U has integer entries. Verify the projection and
    # variance functional directly from its squared entries.
    x = [[(-1 if (i*j + i + 2*j) % 3 == 0 else 1)
          for j in range(s)] for i in range(s)]
    v, profile = [], []
    for i, j, sign in product(range(s), range(s), (1, -1)):
        row = [0]*(2*s)
        row[i], row[s+j] = 1, sign
        v.append(row)
        profile.append(1+Q(sign*x[i][j], 4))
    gram = mul(transpose(v), v)
    assert gram == [[2*s*(i == j) for i in range(2*s)] for j in range(2*s)]
    scaled = mul(v, transpose(v))
    total = sum(profile[i]*a*a*profile[j] for i, row in enumerate(scaled)
                for j, a in enumerate(row)) / (2*s)**2
    assert total == 2*s + Q(1, 8)
    # Check the covariance in residual coordinates independently.
    cov = mul(transpose(v), [[a*t/(2*s) for t in row] for a, row in zip(profile, v)])
    assert norm2(cov) == total
    assert all(cov[i][s+j] == Q(x[i][j], 4*s) for i, j in product(range(s), repeat=2))


def check_padding():
    for r in range(8, 513):
        for n in (r, 2*r-1, 2*r, 3*r+1, 7*r, r*r):
            s = min(n//r, max(k for k in range(1, isqrt(r)+1) if k**3 <= r))
            h = r//(2*s)
            assert 4*s*h >= r and r+2*s*(s-1)*h <= n
            delta4 = Q(s**3, 256*r)
            assert 16*h*delta4/(s*s) <= Q(1, 32)
            gap2 = 4*delta4*Q(h, r)**2
            # Twice the floor bounds the unrounded minimum from above.
            assert gap2 >= Q(s, 1024*r)
    print("Block dimensions, mixture exponent and target separation passed")


def check_asymmetric():
    # Centering in a group of three, and a fourth untouched row.
    # The unnormalized ridge matrix A + tau D is invertible. This form
    # avoids square roots and lets us check the bias by exact enumeration.
    p = [[Q(i == j)-Q(int(i < 3 and j < 3), 3) for j in range(4)]
         for i in range(4)]
    a = [[x*x for x in row] for row in p]
    tau = Q(1, 3)
    m = [[x + (tau*p[i][i] if i == j else 0) for j, x in enumerate(row)]
         for i, row in enumerate(a)]
    inverse = [[(-1)**(i+j)*det([row[:i]+row[i+1:] for l, row in enumerate(m)
                                  if l != j])/det(m) for j in range(4)] for i in range(4)]
    assert mul(m, inverse) == [[int(i == j) for j in range(4)] for i in range(4)]

    def outcomes(profile):
        # A two-point mean-zero variable taking values 1 and -v has variance v.
        for signs in product([True, False], repeat=4):
            x = [Q(1) if s else -v for s, v in zip(signs, profile)]
            prob = prod((v if s else Q(1))/(1+v) for s, v in zip(signs, profile))
            y = mul([x], p)[0]
            yield prob, y, [t*t for t in y]

    def bilinear(x, matrix, y):
        return mul(mul([x], matrix), transpose([y]))[0][0]

    alt = [Q(1, 2), Q(3, 2), Q(1), Q(5, 4)]
    for v in ([Q(1)]*4, alt):
        w = alt[::-1]
        target = bilinear(v, a, w) / 3
        expected = (1+tau) * bilinear(mul([v], a)[0], inverse, mul([w], a)[0]) / 3
        if v[0] == 1:
            assert expected == target
        est = cross = Q(0)
        for (pr, y, f), (ps, z, g) in product(outcomes(v), outcomes(w)):
            est += pr*ps*(1+tau)*bilinear(f, inverse, g)/3
            cross += pr*ps*sum(i*j for i, j in zip(y, z))**2/3
        assert cross == target and est == expected
    print("Exact projected variance and ridge expectation passed for 512 asymmetric outcomes")


def check_limits():
    def maximum(kappa, steps):
        scale = sqrt(2*kappa)
        grid = ((i+.5)*9/steps for i in range(steps))
        return sqrt(2/pi)*9/steps*fsum(exp(-x*x/2)*erf(x/scale)**19 for x in grid)
    for kappa in (.5, 1., .8, 4/3):
        risk = maximum(kappa, 4096)
        assert abs(risk - maximum(kappa, 2048)) < 1e-10
        if kappa == 1:
            assert abs(risk - .05) < 1e-12
        print(f"Reference variance ratio {kappa:.6f}: maximum of 19 risk {risk:.6f}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled")
    for size in (1, 2, 3):
        check_mixture(size)
    for size in range(1, 7):
        check_frame(size)
    check_padding()
    check_asymmetric()
    check_limits()
