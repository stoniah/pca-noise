"""Scaled, finite quadrature for Section 5 of schur-bridge.md. Requires NumPy."""
from itertools import combinations
from math import factorial, pi, prod

import numpy as np


def grid(n, m):
    x, w = np.polynomial.hermite.hermgauss(n)
    # The integrand is symmetric and zero on repeated nodes.
    idx = np.array(list(combinations(range(n), m)))
    y = x[idx]
    measure = factorial(m)*np.prod(w[idx], axis=1)
    for i, j in combinations(range(m), 2):
        measure *= (y[:, j]-y[:, i])**2
    exact = factorial(m)*pi**(m/2)*prod(factorial(i) for i in range(m))/2**(m*(m-1)//2)
    assert abs(measure.sum()/exact-1) < 1e-12
    return y, measure/exact


def test(n, d, points):
    matrices = np.zeros((len(points), d+1, d+1), dtype=complex)
    matrices[:, 0, 0] = 1
    for m in range(1, d+1):
        y, measure = grid(n, m)
        for t, s in enumerate(points):
            eps = s**(-0.75)
            integrand = measure*np.exp(-1j*eps*np.sum(y**3, axis=1)/3)
            integrand /= np.prod(1+1j*eps*y, axis=1)
            for i, j in combinations(range(m), 2):
                integrand /= (1+0.5j*eps*(y[:, i]+y[:, j]))**2
            node_sum = m+1j*eps*y.sum(axis=1)
            for k in range(d+1):
                matrices[t, m, k] = integrand.sum()
                integrand *= node_sum
    assert np.abs(matrices.imag).max() < 1e-9
    return matrices.real


def run():
    points = [16, 64, 256, 1024]
    d = 4
    a = test(24, d, points)
    b = test(42, d, points)
    print(f"Maximum entry change, 24 vs 42 nodes: {np.abs(a-b).max():.4g}")
    target = np.vander(np.arange(d+1), increasing=True)
    for s, matrix in zip(points, b):
        normalized = matrix/matrix[:, :1]
        print(f"s={s:4}: scaled last row amplitude {matrix[d, 0]:.9f}, "
              f"determinant ratio {np.linalg.det(normalized)/np.linalg.det(target):.9f}")


if __name__ == "__main__":
    run()
