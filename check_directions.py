"""Finite rational checks for directions.md and half-leverage.md."""
from fractions import Fraction as Q
from itertools import product
from math import prod


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def signs(k):
    return product((-1, 1), repeat=k)


def check_cube(d):
    # For the uniform sign cube the coordinate errors decouple. Each
    # integrated diagonal entry in units of 4 log 2 is 1/2 by binary MMSE.
    points = list(signs(d))
    for x in points:
        assert sum(Q(1, 2) for _ in x) == Q(d, 2)
        for k in range(d):
            y = x[:k]+(-x[k],)+x[k+1:]
            assert dot(x, y) == d-2
            assert Q((x[k]-y[k])**2, 2*d-2*dot(x, y)) == 1
    assert len(points)*d//2 == d*2**(d-1)


def check_span(d):
    vectors = list(signs(d))
    for x, y in product(vectors, repeat=2):
        a = dot(x, y)
        for j in range(d):
            direct = (Q(1, d) if abs(a) == d else
                      Q(2*d-2*a*x[j]*y[j], d*d-a*a))
            split = sum(Q((x[j]+s*y[j])**2, 2*d+2*s*a)
                        for s in (-1, 1) if d+s*a)
            assert direct == split


def reflection(t):
    # A dense rational orthogonal reflection gives U=[I;O]/sqrt(2).
    r = len(t)
    O = [[int(i == j)-Q(2*t[i]*t[j], dot(t, t))
          for j in range(r)] for i in range(r)]
    I = [[Q(int(i == j)) for j in range(r)] for i in range(r)]
    V = I+O
    n = 2*r
    P = [[dot(a, b)/2 for b in V] for a in V]
    R = [[2*P[i][j]-int(i == j) for j in range(n)] for i in range(n)]
    for k in range(1, 5):
        d = [[Q((i*j+k*i*i+3*j) % 13-6, 8) for j in range(k)] for i in range(n)]
        def block(i, j):
            return [sum(P[i][l]*P[l][j]*d[l][u] for l in range(n))
                    for u in range(k)]
        mass = loss = energy = capture = Q(0)
        for i, j in product(range(n), repeat=2):
            x = block(i, j)
            z = [a+b for a, b in zip(d[i], d[j])]
            mass += dot(x, x)
            loss += R[i][j]**2*dot(z, z)
            energy += R[i][j]*dot(x, z)
            if dot(z, z):
                capture += dot(x, z)**2/dot(z, z)
        assert energy == 2*mass and loss == 8*mass
        assert capture >= mass/2


def normal_moment(n):
    return 0 if n % 2 else prod(range(1, n, 2))


def score():
    # Integrate the mixed fourth Wick polynomial under a nonspherical
    # Gaussian. Use rational linear forms of three independent normals.
    for a, b in product([(1, 0, 0), (1, 1, 0), (1, -2, 3)], repeat=2):
        x = (2*a[0]+a[2], a[1]-a[2], a[2])
        y = (2*b[0]+b[2], b[1]-b[2], b[2])
        fourth = sum(x[i]*x[j]*y[k]*y[l]*prod(
            normal_moment((i, j, k, l).count(h)) for h in range(3))
            for i, j, k, l in product(range(3), repeat=4))
        for t in (Q(1), Q(4, 3)):
            exact = (fourth-t*(dot(a, a)*dot(y, y)+dot(b, b)*dot(x, x)
                               + 4*dot(a, b)*dot(x, y))
                     + t*t*(dot(a, a)*dot(b, b)+2*dot(a, b)**2))
            assert exact == ((dot(x, x)-t*dot(a, a))*(dot(y, y)-t*dot(b, b))
                             + 2*(dot(x, y)-t*dot(a, b))**2)


if __name__ == "__main__":
    for d in range(1, 6):
        check_cube(d)
        check_span(d)
    for t in [(1, 2), (1, 2, 3), (2, 2, -3, 5)]:
        reflection(t)
    score()
    print("Signed directions, span split, two-basis reflection and Wick score passed")
