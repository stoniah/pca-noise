"""Check the estimator and compare null procedures on paired residuals."""
from itertools import product
from math import erfc, sqrt
from statistics import NormalDist

import numpy as np

from overlap import ResidualOverlap


def frame(s):
    u = np.zeros((2*s*s, 2*s))
    for k, (i, j, sign) in enumerate(product(range(s), range(s), [1, -1])):
        u[k, i], u[k, s+j] = 1, sign
    return u / sqrt(2*s)


def exact_risk(model, v, w):
    # Gaussian residuals: Isserlis gives Cov(y_i^2,y_j^2) = 2 Sigma_ij^2.
    p = model.u @ model.u.T
    def moments(profile):
        sigma = (p * profile) @ p
        a = model.active
        sub = sigma[np.ix_(a, a)]
        cov = 2 * sub**2 / np.outer(model.root, model.root)
        return sigma, np.diag(sub) / model.root, cov
    a, x, cx = moments(v)
    b, z, cz = moments(w)
    k = model.kernel / model.rank
    target = np.sum(a*b) / model.rank
    mean = x @ k @ z
    variance = (x @ k @ cz @ k @ x + z @ k @ cx @ k @ z
                + np.trace(cx @ k @ cz @ k))
    return target, mean, variance


def check_estimator(rng):
    # A singular Hadamard square, also with an exactly zero projection row.
    u = np.vstack([frame(3), np.zeros((1, 6))])
    model = ResidualOverlap(u)
    v = rng.uniform(.5, 1.5, len(u))
    w = rng.uniform(.5, 1.5, len(u))
    target, mean, var = exact_risk(model, v, w)
    p = u @ u.T
    values = []
    for _ in range(100):
        y = (rng.normal(size=(500, len(u))) * np.sqrt(v)) @ p
        z = (rng.normal(size=(500, len(u))) * np.sqrt(w)) @ p
        a = (y[:, model.active]**2 / model.root).T
        b = (z[:, model.active]**2 / model.root).T
        values.extend(np.sum(a * (model.kernel @ b), axis=0) / model.rank)
    assert np.isclose(values[-1], model.estimate(y[-1], z[-1], clip=False))
    assert abs(np.mean(values) - mean) < 6*sqrt(var/len(values))
    assert abs(np.var(values)/var - 1) < .12
    assert np.allclose(exact_risk(model, np.ones(len(u)), w)[:2],
                       np.mean(w[:-1]))
    print("singular example: target, analytic mean and empirical mean",
          *(round(x, 6) for x in (target, mean, np.mean(values))))
    print("analytic and empirical variance", round(var, 6), round(np.var(values), 6))
    for n, r in [(32, 32), (32, 18), (32, 4), (32, 1)]:
        u = np.linalg.qr(rng.normal(size=(n, r)))[0]
        m = ResidualOverlap(u)
        v, w = rng.uniform(.5, 1.5, size=(2, n))
        target, mean, variance = exact_risk(m, v, w)
        assert abs(mean-target) <= 2.25*m.tau and variance >= 0
        y, z = u @ rng.normal(size=r), u @ rng.normal(size=r)
        normal, mc = m.pvalues(y, z, rng=rng)
        assert 0 <= normal <= 1 and 0 < mc <= 1


def pair_study(rng, r=256, reps=5000, draws=19, mode="constant"):
    # P consists of r two-row demeaning blocks. Its normalized Hadamard
    # square B averages each pair. The residual squares are in its range,
    # so the proposed estimate is the mean of a_j^2 b_j^2.
    assert r % 2 == 0 and mode in {"constant", "matched", "opposed"}
    u = np.repeat(np.eye(r), 2, axis=0) / sqrt(2)
    u[1::2] *= -1
    rotate = np.eye(r)
    if mode != "constant":
        rotate = np.kron(np.eye(r//2), np.array([[1., 1.], [1., -1.]])/sqrt(2))
    model = ResidualOverlap(u @ rotate)
    counts = np.zeros(3, dtype=int)
    for start in range(0, reps, 100):
        size = min(100, reps-start)
        a, b = rng.normal(size=(2, size, r))
        if mode != "constant":
            scales = np.sqrt(np.tile([1.5, .5], r//2))
            a *= scales
            b *= scales if mode == "matched" else scales[::-1]
        w = a*b
        observed = np.abs(w.sum(axis=1))
        theta = np.clip(np.mean(w*w, axis=1), .25, 2.25)
        if start == 0:
            assert np.isclose(model.estimate(u @ a[0], u @ b[0]), theta[0])
        signs = 2*rng.integers(2, size=(2, size, draws, r), dtype=np.int8)-1
        raw_signs = (signs[0]+signs[1])/2
        naive = np.abs(np.einsum("ijk,ik->ij", raw_signs, w))
        rotated = (a @ rotate)*(b @ rotate)
        basis = np.abs(np.einsum("ijk,ik->ij", signs[0], rotated))
        adjusted = basis * np.sqrt(theta/np.mean(rotated**2, axis=1))[:, None]
        for j, scores in enumerate([naive, basis, adjusted]):
            counts[j] += (observed > scores.max(axis=1)).sum()
    print("paired Gaussian simulation, rank, replicates, flips", mode, r, reps, draws)
    print("rejections: raw residual, orthonormal, adjusted", *counts)
    print("exhaustive raw 5% limiting rate", erfc(NormalDist().inv_cdf(.975)/2))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    generator = np.random.default_rng(20261230)
    print("NumPy", np.__version__)
    check_estimator(generator)
    for mode in ("constant", "matched", "opposed"):
        pair_study(generator, mode=mode)
