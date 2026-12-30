"""Gaussian sphericity with complete pair blocks. NumPy only."""
import numpy as np

from pair_sphericity import design_weight, score


def run(k, seed, r=384):
    assert r % k == 0
    d = k-1
    frame = []
    for i in range(k):
        for j in range(i):
            for sign in (-1, 1):
                row = np.zeros(k)
                row[i], row[j] = 1, sign
                frame.append(row/np.sqrt(2*d))
    u = np.array(frame)
    v = np.tile([.5, 1.5], len(u)//2)
    cov = (u.T*v) @ u
    assert np.allclose(cov, (1-.5/d)*np.eye(k)+.5/d)
    c, low, high = design_weight(u, k*.25/d)
    assert np.allclose(c, np.ones((k, k))/k) and np.isclose(low, high)
    chol = np.linalg.cholesky(cov)
    streams = [np.random.default_rng(s) for s in np.random.SeedSequence(seed).spawn(3)]

    def draw(rng, n, signal=False):
        result = []
        for start in range(0, n, 200):
            x = rng.normal(size=(min(n-start, 200), r//k, k))
            if signal:
                x = x @ chol.T
            w = x*x
            scale = w.mean(axis=(1, 2))
            energy = w.sum(axis=2)
            stat = ((energy/scale[:, None]-k)**2).sum(axis=1)-2*r
            stat /= np.sqrt(r*k)
            # Sum the fourth powers of the two residuals on each edge.
            fourth = (w*w).sum(axis=(1, 2))
            proxy = ((d-3)*fourth+3*(energy**2).sum(axis=1))/(6*d*r*scale**2)-1
            if start == 0:
                full = np.kron(np.eye(r//k), c)/np.sqrt(r//k)
                assert np.allclose(stat, score(x.reshape(len(x), r), full))
                direct = ((x @ u.T)**4).sum(axis=(1, 2))*d/(3*r*scale**2)-1
                assert np.allclose(proxy, direct)
            result.append(np.stack((stat, proxy), axis=1))
        return np.vstack(result)

    critical = np.sort(draw(streams[0], 19999), axis=0)[-1000]
    null = draw(streams[1], 10000)
    alt = draw(streams[2], 10000, True)
    print("k", k, "H", .25/d, "null", (null > critical).sum(axis=0),
          "alt", (alt > critical).sum(axis=0))


if __name__ == "__main__":
    for size in (2, 4, 8):
        run(size, 9500+size)
