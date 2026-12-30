"""Independent quadratures for edge-global.md. Needs SciPy, NumPy and mpmath."""
import numpy as np
from scipy.special import airy, roots_legendre

from minor_pfaffian import cdf, mp, threshold


def airy_laws(s, count, end):
    # x = s + t, 0 <= t <= end. Include sqrt weights at both ends.
    nodes, weights = roots_legendre(count)
    t = (1 + nodes)*end/2
    unit = np.sqrt(weights*end/2)
    root = np.outer(unit, unit)
    a, ap, _, _ = airy(s+t[:, None]+t[None, :])
    H = root*a
    identity = np.eye(count)
    scalar = np.linalg.det(identity-H)

    # Matrix reduction. P = H^2, D = -d_2 P - Ai(x)Ai(y)/2.
    P = H@H
    v = unit*airy(s+t)[0]
    D = -H@(ap*root)-np.outer(v, v)/2
    # The boundary terms at the finite cutoff are exponentially small.
    assert np.max(abs(D+D.T)) < 1e-10
    r = (unit-H@unit)/2
    M = np.block([[identity-P-np.outer(v, r), -D],
                  [np.outer(unit, r), identity-np.outer(unit, v/2)]])
    matrix = np.linalg.det(M)
    assert scalar > 0 and abs(matrix/scalar**2-1) < 1e-9
    return scalar, np.linalg.norm(np.linalg.inv(M), 2), np.sqrt(matrix)


def derivative_check(s=0):
    # Differentiate the scalar determinant analytically and check by finite
    # differences of the square root of the two by two block determinant.
    nodes, weights = roots_legendre(96)
    t = (1 + nodes)*10
    unit = np.sqrt(weights*10)
    root = np.outer(unit, unit)
    x = s+t[:, None]+t[None, :]
    a, ap, _, _ = airy(x)
    m = np.eye(len(t))-root*a
    d = np.linalg.solve(m, root*ap)
    dd = np.linalg.solve(m, x*root*a)
    f = -np.linalg.det(m)*np.trace(d)
    fp = np.linalg.det(m)*(np.trace(d)**2-np.trace(d@d+dd))
    step = 0.004
    a, b, c, e, g = (airy_laws(s+k*step, 80, 19)[2] for k in range(-2, 3))
    assert abs((a-8*b+8*e-g)/(12*step)-f) < 1e-8
    assert abs((-a+16*b-30*c+16*e-g)/(12*step**2)-fp) < 1e-8
    print(f"f1({s}) = {f:.8f}, f1'({s}) = {fp:.8f}, square ratio coefficient = {2.5*4**(1/3)*fp/f:.6f}")


def table():
    # Coarse and fine quadrature, increasing both node count and interval.
    sizes = ((16, 8), (32, 16), (64, 32), (128, 64), (64, 64), (64, 63), (65, 64))
    print("s   F1   inverse norm   n^(2/3) (H-F1) for", *sizes)
    for s in (-5, -4, -3, -2, 0, 2):
        law, norm, _ = airy_laws(s, 112, 23)
        old, _, _ = airy_laws(s, 72, 19)
        assert abs(old/law-1) < 1e-9
        differences = []
        for n, p in sizes:
            with mp.workdps(110):
                value = cdf(n, p, threshold(n, p, s))
            with mp.workdps(160):
                new = cdf(n, p, threshold(n, p, s))
                assert abs(value-new) < mp.mpf("1e-25")
            differences.append(n**(2/3)*(float(new)-law))
        print(s, f"{law:.9f}", f"{norm:.1f}", *(f"{v:+.6f}" for v in differences), flush=True)


if __name__ == "__main__":
    derivative_check()
    table()
