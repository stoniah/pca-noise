"""Seeded four-column experiments and a small exhaustive implementation check."""
from itertools import product

import numpy as np

from multi import ResidualOverlap, pvalue


def test_dense():
    rng = np.random.default_rng(42)
    u = np.linalg.qr(rng.normal(size=(6, 2)))[0]
    t = rng.normal(size=(2, 3))
    y = u @ t
    fit = ResidualOverlap(u)

    class AllBits:
        @staticmethod
        def integers(high, size, dtype):
            assert high == 2 and size == (64, 2, 3)
            return np.array(list(product(range(2), repeat=6)), dtype=dtype).reshape(size)

    # Independent enumeration of just the first row's relative signs.
    count = 0
    for word in product((-1, 1), repeat=3):
        g = np.diag(np.sum(t*t, axis=0))
        for j in range(3):
            for k in range(j):
                z = t[:, j]*t[:, k]
                var = 2*fit.estimate(y[:, j], y[:, k])
                g[j, k] = g[k, j] = ((word[j]*word[k]*z[0]+z[1])
                                      * np.sqrt(var)/np.linalg.norm(z))
        count += int(np.linalg.eigvalsh(g)[-1] >= np.linalg.norm(t, 2)**2)
    assert pvalue(fit, y, rng=AllBits(), draws=64) == (8*count+1)/65
    for method in ("gaussian", "signs"):
        p = pvalue(fit, y, rng=rng, draws=131, reference=method)
        assert 1 <= round(132*p) <= 132
    assert pvalue(fit, np.zeros_like(y), rng=rng, draws=3) == 1
    print("Dense sign rank checked against all 64 choices")


def rotate(t):
    out = np.empty_like(t)
    out[:, 0::2] = t[:, 0::2]+t[:, 1::2]
    out[:, 1::2] = t[:, 0::2]-t[:, 1::2]
    return out/np.sqrt(2)


def sample(rng, design, size, r):
    shape = (size, r, 4)
    if design == "matched":
        scale = np.sqrt(np.tile([.5, 1.5], r//2))[None, :, None]
        return scale*rng.standard_normal(shape)
    # First row in each pair has centered, standardized skew two-point noise.
    x = (3*(rng.random(shape) < 1/3)-1)/np.sqrt(2)
    y = 2*rng.integers(2, size=shape, dtype=np.int8)-1
    if design == "separated":
        return (x-y)*np.sqrt(np.array([1.5, 1., .75, .5])/2)
    if design == "jumps":
        x += r**.25*((rng.random(shape) < 1/r)-1/r)
        return (x-y)/np.sqrt(2)
    raise ValueError(design)


def trial(rng, design, size, r, draws, check):
    t = sample(rng, design, size, r)
    z = rotate(t)
    a, b = np.triu_indices(4, 1)
    target = np.sum((t[:, :, a]*t[:, :, b])**2, axis=1)
    scale = np.sqrt(np.clip(target, .25*r, 2.25*r))
    if check:
        u = np.repeat(np.eye(r), 2, axis=0)/np.sqrt(2)
        u[1::2] *= -1
        fit = ResidualOverlap(rotate(u[None].transpose(0, 2, 1))[0].T)
        y = u @ t[0]
        assert np.allclose(fit.u.T @ y, z[0])
        assert np.allclose(scale[0]**2, [r*fit.estimate(y[:, j], y[:, k])
                                          for j, k in zip(a, b)])

    def sign_cross(coords):
        signs = 2*rng.integers(2, size=(size, draws, *coords.shape[1:]), dtype=np.int8)-1
        signed = coords[:, None]*signs
        return (signed.swapaxes(-1, -2) @ signed)[:, :, a, b]

    observed = t.swapaxes(1, 2) @ t
    score = np.linalg.eigvalsh(observed)[:, -1]
    copies = np.broadcast_to(observed[:, None], (size, draws, 4, 4)).copy()

    def rejects(cross):
        copies[:, :, a, b] = copies[:, :, b, a] = cross
        top = np.linalg.eigvalsh(copies)[:, :, -1].max(axis=1)
        return np.count_nonzero((score > top) & ~np.isclose(score, top, rtol=1e-12))

    raw = sign_cross(np.repeat(t, 2, axis=1)/np.sqrt(2))
    basis = sign_cross(z)
    norm = np.linalg.norm(z[:, :, a]*z[:, :, b], axis=1)
    factors = np.divide(scale, norm, out=np.zeros_like(scale), where=norm > 0)
    normal = rng.standard_normal(basis.shape)*scale[:, None]
    return np.array([rejects(raw), rejects(basis), rejects(basis*factors[:, None]),
                     rejects(normal)])


if __name__ == "__main__":
    test_dense()
    rng = np.random.default_rng(20261230)
    print("3000 trials, rank 192, 19 draws | raw, rotated, adjusted, Gaussian")
    for design in ("matched", "separated", "jumps"):
        counts = sum(trial(rng, design, 50, 192, 19, i == 0) for i in range(60))
        print(design, counts.tolist())
