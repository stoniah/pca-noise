"""Independent finite Gaussian channel quadrature and projection diagnostics."""
from itertools import product

import numpy as np
from scipy.special import roots_hermitenorm, roots_legendre, softmax


def integrate(points, nodes):
    # Standard-deviation parameter u = sqrt(snr). Integrate to u = 18.
    z, w = roots_hermitenorm(nodes)
    grid = np.array(list(product(z, repeat=2)))
    weights = np.outer(w, w).ravel()/(2*np.pi)
    t, dt = roots_legendre(nodes)
    values = []
    for x in points:
        diff = points-x
        norm = (diff**2).sum(axis=1)
        linear = grid @ diff.T
        total = np.zeros((2, 2))
        for u, step in zip(9*(t+1), 9*dt):
            err = softmax(u*linear-u*u*norm/2, axis=1) @ diff
            total += 2*u*step*((err.T*weights) @ err)
        values.append(total/(4*np.log(2)))
    return np.array(values)


def diagnostic(points, nodes):
    A = integrate(points, nodes)
    traces = np.trace(A, axis1=1, axis2=2)
    mult = (points[:, None] == points).all(axis=2).sum(axis=1)
    target = np.log2(len(points)/mult)/2
    slack = []
    for i, x in enumerate(points):
        for j, y in enumerate(points[:i]):
            if not np.array_equal(x, y):
                v = x-y
                D = A[i]+A[j]-np.outer(v, v)/(v @ v)
                slack.append(np.linalg.eigvalsh(D)[0])
    return max(abs(traces-target)), min(slack)


def projections(seed=3179):
    rng = np.random.default_rng(seed)
    for n, r in [(32, 16), (40, 16), (60, 16), (24, 16), (64, 32)]:
        worst, missed = np.inf, 0
        for trial in range(40):
            if n == 2*r:
                O = np.linalg.qr(rng.normal(size=(r, r)))[0]
                U = np.vstack([np.eye(r), O])/np.sqrt(2)
            else:
                U = np.linalg.qr(rng.normal(size=(n, r)))[0]
            P = U @ U.T
            d = rng.uniform(-1, 1, (n, 9))
            d -= np.diag(P) @ d/r
            A = np.einsum("ij,il,ik->ljk", U, d, U)
            M = (A*A).sum()
            other = M+((1-2*np.diag(P)) @ (d*d).sum(axis=1))
            locals_ = A @ U.T
            local = sum(np.linalg.norm(C, 2)**2 for C in locals_.transpose(2, 0, 1))
            ratio = local*np.log2(2*n)*(M+other)/M**2
            assert ratio > 1-1e-10
            worst = min(worst, ratio)
            missed += int(other > M+1e-8)
        print("n,r,min ratio,complement larger", n, r, round(worst, 4), missed)


if __name__ == "__main__":
    for pts in [[[0, 0], [1, 0]], [[0, 0], [1, 0], [0, 1], [1, 1]],
                [[0, 0], [0, 0], [1, 0], [.5, 1.5], [2, -.5]]]:
        for order in (40, 80, 120):
            print(len(pts), order, *diagnostic(np.array(pts), order))
    projections()
