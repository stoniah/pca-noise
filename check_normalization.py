"""Audit the Gaussian-to-sphere displacement. No simulation is used in exact()."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, prod


def gaussian(k):
    return 0 if k % 2 else prod(range(1, k, 2))


def radius(d, k):
    assert k % 2 == 0
    return prod(range(d, d+k, 2))


@lru_cache(None)
def frame(a, b):
    """E[r^a s^b] for two Haar rows, by decomposing an independent Gaussian."""
    p = len(a)
    if any((u+v) % 2 for u, v in zip(a, b)) or sum(b) % 2 or sum(a) % 2:
        return F(0)
    # Write H = Z r + R s, H standard Gaussian independent of r.
    prev = F(prod(gaussian(u) for u in a), radius(p, sum(a)))
    if not sum(b):
        return prev
    total = prev*prod(gaussian(v) for v in b)
    for k in product(*(range(v+1) for v in b)):
        d = sum(k)
        if d == 0 or d % 2:
            continue
        multi = prod(comb(v, j) for v, j in zip(b, k))
        a1 = tuple(u+j for u, j in zip(a, k))
        b1 = tuple(v-j for v, j in zip(b, k))
        total -= multi*gaussian(d)*radius(p-1, sum(b1))*frame(a1, b1)
    return total/radius(p-1, sum(b))


def haar(y):
    # E = V' diag(W-I) V. Use *uncentered* diagonal weights y_i-1.
    p = len(y)
    z = (0,)*p
    def powers(*indices):
        return tuple(indices.count(i) for i in range(p))
    mu = F(sum(y), p)
    b = [v-mu for v in y]
    t2 = sum(v*v for v in b)
    mean = p*sum((v-1)*frame(powers(0, 0, i, i), z) for i, v in enumerate(y))
    assert mean == mu-1+2*b[0]/(p+2)
    radial = p*sum((x-1)*(v-1)*frame(powers(0, 0, i, i, j, j), z)
                   for i, x in enumerate(y) for j, v in enumerate(y))
    assert radial == ((mu-1)**2+4*(mu-1)*b[0]/(p+2)
                      +(2*t2+8*b[0]**2)/((p+2)*(p+4)))
    for a in range(1, p):
        moment = 0
        for i, j in product(range(p), repeat=2):
            single = frame(powers(0, a, i, i, 0, a, j, j), z)
            double = frame(powers(0, a, i, i), powers(0, a, j, j))
            moment += (y[i]-1)*(y[j]-1)*p*(single+(p-1)*double)
        expected = (2*t2+4*(b[0]**2+b[a]**2)-8*(b[0]+b[a])**2/(p+4))
        expected /= (p+1)*(p+2)*(p+6)
        assert moment == expected, (y, a, moment, expected)
    return p-1


def kernel():
    # Degree-14 even polynomial times (1-x^2)^4 on [-1,1].
    def base(j):
        return sum((-1)**i*comb(4, i)*F(2, 1+2*(i+j)) for i in range(5))
    a = [[base(i+j) for j in range(8)]+[int(i == 0)] for i in range(8)]
    for i in range(8):
        a[i] = [v/a[i][i] for v in a[i]]
        for j in range(8):
            if j != i:
                a[j] = [x-a[j][i]*y for x, y in zip(a[j], a[i])]
    coeff = [r[-1] for r in a]
    # Integrate directly after expanding the product.
    poly = [F(0)]*13
    for i, c in enumerate(coeff):
        for j in range(5):
            poly[i+j] += c*(-1)**j*comb(4, j)
    for d in range(17):
        integral = sum(v*F(1+(-1)**d, 2*i+d+1) for i, v in enumerate(poly))
        if d < 16:
            assert integral == int(d == 0)
        else:
            assert integral != 0
    return coeff


def powers_check():
    e, k = F(1, 10000), F(3, 50)
    # Dyadic shell interpolation, the very close gap and the discarded event.
    assert -F(1, 6)+3*e+e+k < -F(105, 1000)
    assert 8*e-F(105, 1000) < -F(1, 10)
    assert -F(1, 3)+k+10*e < -F(1, 10)
    assert -2*(k-e)+14*e < -F(1, 10)
    assert (-F(1, 3)+k+8*e)/2+2*e < -F(1, 10)
    # Moving average and polynomial smoothing error bounds.
    rho, delta = F(1, 400), F(1, 32)
    assert 3*e < rho
    assert rho+e+16*(rho-delta) < -F(2, 5)
    assert rho+e-F(3, 5) < -F(2, 5)
    assert -F(1, 3)-F(1, 10)+2*delta < -F(11, 30)
    assert -F(2, 3)+28*e+3*delta < -F(11, 30)
    assert -F(1, 2)+e+F(2, 32) < -F(2, 5)
    assert F(10, 3)+F(11, 30) == F(37, 10)
    for s in (F(1, 7), F(1, 2), F(1), F(5, 4), F(5)):
        g, b = s*s, (1+s)**2
        far = (b-abs(1-g))/(2*b)+max(0, g-1)/b
        assert far == s/(1+s)
        assert -2*b*(b-1)/g+2*b*b*far/g == -2*b/s
        assert (-2*b*(b-1)/g+2*b)/2 == -2*b/s
        # Derivative in subtracting a common amount from both dimensions.
        assert (1+s)*(1+1/s) == b/s


def exact():
    kernel()
    powers_check()
    checks = 0
    for p in range(2, 10):
        for y in ([3]*p, list(range(p, 0, -1)),
                  [8]+[2]*(p//2)+[0]*(p-1-p//2), [4]+[0]*(p-1)):
            checks += haar(y)
    print(f"{checks} exact Haar second moments, degree-15 cancellation and normalization scales passed")


def numerical():
    import numpy as np
    # Generalized eigenvalue path W v = lambda(t) (I + t diag(W-I)) v.
    rng = np.random.default_rng(998763)
    count = 0
    for n, p in ((8, 4), (7, 7), (4, 9), (3, 15)):
        for _ in range(40):
            v = np.linalg.qr(rng.normal(size=(p, p)))[0]
            y = np.zeros(p)
            y[:min(n, p)] = np.linspace(3.2, 0.1, min(n, p))
            w = (v*y)@v.T
            d = w.diagonal()-1
            e = (v.T*d)@v
            def top(t):
                z = 1+t*d
                return np.linalg.eigvalsh(w/np.sqrt(np.outer(z, z)))[-1]
            step = 0.001
            vals = np.array([top(i*step) for i in (-2, -1, 0, 1, 2)])
            first = vals @ [1, -8, 0, 8, -1]/(12*step)
            second = vals @ [-1, 16, -30, 16, -1]/(24*step**2)
            predicted = y[0]*e[0, 0]**2+y[0]**2*np.sum(e[0, 1:]**2/(y[0]-y[1:]))
            np.testing.assert_allclose(first, -y[0]*e[0, 0], atol=2e-8, rtol=2e-8)
            np.testing.assert_allclose(second, predicted, atol=1e-7, rtol=2e-7)
            count += 1
    print(f"Linear and quadratic response checked by finite differences on {count} matrices")


if __name__ == "__main__":
    exact()
