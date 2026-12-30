"""Complex count weights. Direct ordered moments versus the signed pin formula."""
from fractions import Fraction
from functools import lru_cache

import numpy as np
from mpmath import mp

from check_contour import contour
from exterior_test import derivatives


def pfaffian(mat):
    # Dense complex moment matrices with nonzero successive pivots in these tests.
    a = [row[:] for row in mat]
    out = mp.one
    for k in range(0, len(a), 2):
        pivot = a[k][k+1]
        out *= pivot
        for i in range(k+2, len(a)):
            u, v = a[k][i]/pivot, a[k+1][i]/pivot
            for j in range(i+1, len(a)):
                a[i][j] -= u*a[k+1][j]-v*a[k][j]
    return out


def symplectic(size, alpha, t, z):
    # Confluent Vandermonde, one polynomial and its derivative per point.
    # alpha=None is Gaussian. The tests use t>0.
    assert t > 0
    full, tail = [mp.zero], [mp.zero]
    for k in range(1, 4*size-2):
        if alpha is None:
            full.append(mp.gamma(mp.mpf(k)/2) if k % 2 else mp.zero)
            tail.append(mp.gammainc(mp.mpf(k)/2, t*t)/2)
        else:
            full.append(mp.gamma(alpha+k))
            tail.append(mp.gammainc(alpha+k, t))

    def integral(w):
        values = [x+(w-1)*y for x, y in zip(full, tail)]
        return pfaffian([[(j-i)*values[i+j] if i != j else mp.zero
                          for j in range(2*size)] for i in range(2*size)])
    return integral(z)/integral(mp.one)


def upper(size, eta, t):
    # Direct monomial skew moments on x>y>t. Valid even when eta<=0 since t>0.
    a = [2**(eta+i)*mp.gammainc(eta+i, t/2) for i in range(size)]
    doubled = [mp.gammainc(2*eta+k, t) for k in range(2*size)]
    j0 = [[mp.zero]*size for _ in range(size)]
    for i in range(size-1):
        for j in range(i+1):
            b = 2*(eta+i)*j0[i][j]+4*doubled[i+j]-2*t**(eta+i)*mp.exp(-t/2)*a[j]
            j0[i+1][j], j0[j][i+1] = b, -b
    return j0, a


def orthogonal(size, d, t, z):
    eta = (d+1)/2
    tail, b = upper(size, eta, t)
    a = [2**(eta+i)*mp.gamma(eta+i) for i in range(size)]
    ids = range(size)
    base = [[mp.zero]*size for _ in ids]
    for i in ids:
        for j in range(i+1, size):
            v = mp.betainc(eta+i, eta+j, 0, mp.mpf('.5'), regularized=True)
            base[i][j] = a[i]*a[j]*(1-2*v)

    def integral(w):
        mat = [[base[i][j]+(w*w-1)*tail[i][j]+(w-1)*(b[i]*a[j]-a[i]*b[j])
                for j in ids] for i in ids]
        if size % 2:
            mat = [row+[a[i]+(w-1)*b[i]] for i, row in enumerate(mat)]
            mat.append([mp.zero]*(size+1))
        return pfaffian(mat)
    return integral(z)/integral(mp.one)


def pins(size, d, t):
    # Continuous Pfaffian minor summation on the ordered integration region.
    eta = (d+1)/2
    pair, one = upper(size, eta, t)
    p = mp.matrix(size)
    for i in range(size):
        for j in range(i+1):
            p[i, j] = (-1)**j*mp.binomial(i+d, i-j)/mp.factorial(j)
    j0, a = p*mp.matrix(pair)*p.T, p*mp.matrix(one)
    c = (-1)**(size-1)*2**(-eta)*mp.gamma(mp.mpf(size+1)/2)/mp.gamma((size+d)/2)

    @lru_cache(None)
    def pf(ids):
        if not ids:
            return mp.one
        i = ids[0]
        return sum((-1)**(k+1)*(a[i] if j == size else j0[i, j])
                   *pf(ids[1:k]+ids[k+1:]) for k, j in enumerate(ids[1:], 1))

    out = [mp.zero]*(size+1)

    def subsets(start, ids, weight):
        # Only disjoint adjacent pairs survive in a tridiagonal Pfaffian.
        out[len(ids)] += weight*pf(ids)
        if start < size:
            out[len(ids)+1] -= weight*c*pf(ids+(size-1, size))
        for i in range(start, size-1):
            link = -mp.factorial(i+1)*mp.rgamma(i+1+d)/4
            subsets(i+2, ids+(i, i+1), weight*link)
    subsets(0, (), mp.one)
    return out


def parameters(size, d, s):
    v = mp.sqrt(size-.5)
    if d is None:
        return (mp.sqrt(2)*v+s/(mp.sqrt(2)*mp.root(v, 3)),
                1/(4*mp.root(v, 3)**4), mp.zero)
    u = mp.sqrt(size+d-mp.mpf('.5'))
    root = mp.root(1/u+1/v, 3)
    return (u+v)**2+s*(u+v)*root, root**4/4, 4*u*v/(u+v)**2


def finite_checks(digits):
    with mp.workdps(digits):
        errors = []
        z = mp.mpc(-1, 2)
        for size in (2, 3, 6, 9):
            for d in map(mp.mpf, ('-.999999', '0', '.25', '1', '40')):
                t = parameters(size, d, 0)[0]
                poly = pins(size, d, t)
                actual = orthogonal(size, d, t, z)
                expected = sum(x*(1-z*z)**(k//2)*(1-z if k % 2 else 1)
                               for k, x in enumerate(poly))
                errors.append(abs(actual-expected))
        for n in (1, 2, 4, 6):
            for d in map(mp.mpf, ('-1.999999', '-1.5', '-1', '-.25', '0', '1.5', '40')):
                t = parameters(2*n+1, d, -1)[0]
                poly = pins(2*n+1, d, t)
                actual = symplectic(n, d+1, t, z)
                expected = sum(x*(1-z)**k for k, x in enumerate(poly[::2]))
                errors.append(abs(actual-expected))
        print(digits, "digits,", len(errors), "complex count tests, max error", mp.nstr(max(errors), 4))
        assert max(errors) < mp.mpf('1e-40')


@lru_cache(None)
def coefficients(tau):
    return contour(tau, 5)


def expansion(tau, s, z, nodes):
    w = np.sqrt(1-z)
    f = (derivatives(s, w, 5, nodes)+derivatives(s, -w, 5, nodes))/2
    return np.array([f[0]]+[sum(float(c)*s**j*f[k] for (j, k), c in row.items())
                           for row in coefficients(tau)])


def endpoint_checks():
    for digits in (100, 155):
        with mp.workdps(digits):
            errors = []
            for d in (1, 2):
                for size in (5, 7, 9, 11):
                    for t in (mp.mpf('.5'), mp.mpf('9')):
                        a = pins(size, mp.mpf(-d), t)
                        b = pins(size-d, mp.mpf(d), t)+[0]*d
                        errors.append(max(abs(x-y) for x, y in zip(a, b, strict=True)))
            print(digits, "digits, 16 endpoint polynomial tests, max error", mp.nstr(max(errors), 4))
            assert max(errors) < mp.mpf('1e-80')


def run():
    endpoint_checks()
    finite_checks(105)
    finite_checks(155)
    s, z = -1, 1+2j
    print("GSE, continued LSE and rectangular LSE at z=1+2i, absolute errors at orders 0, 2, 5")
    for n in (4, 8, 16, 32):
        for name in ("Gaussian", "continued", "rectangular"):
            def exact(digits):
                with mp.workdps(digits):
                    d = {"Gaussian": None, "continued": mp.mpf('-1.5'),
                         "rectangular": mp.mpf(200*n)}[name]
                    t, h, tau = parameters(2*n+1, d, s)
                    y = symplectic(n, None if d is None else d+1, t, mp.mpc(z))
                    return y, float(h), Fraction.from_float(float(tau))
            # At size 32 with d=6400 even 164 digits lose the leading value.
            a, h, tau = exact(120+5*n)
            b = exact(180+5*n)[0]
            assert abs(a-b) < mp.mpf('1e-30')
            low = expansion(tau, s, z, 72)
            high = expansion(tau, s, z, 112)
            assert max(abs(low-high)) < 1e-8
            err = abs(complex(b)-np.cumsum(high*h**np.arange(6)))
            assert err[5] < 2e-6
            print(name, n, *(f"{err[k]:.5g}" for k in (0, 2, 5)), flush=True)


if __name__ == "__main__":
    run()
