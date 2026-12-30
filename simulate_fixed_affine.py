"""Paired, unbiased comparisons of integrated conditional CDF squared errors.

Set VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 for predictable CPU use.
The standard errors are across independent triples, with no Monte Carlo flips.
"""
import numpy as np

from edge_signs import edge, fixed_affine, fixed_shift


def trial(rng, n, p, count):
    b, h = edge(n, p)
    g = rng.normal(size=(3*count, n, p))
    gram = g.transpose(0, 2, 1) @ g if p <= n else g @ g.transpose(0, 2, 1)
    lam = p*np.linalg.eigvalsh(gram)[:, -1]/np.trace(gram, axis1=-1, axis2=-2)
    y, y1, y2 = ((lam-b)/h).reshape(3, count)
    first = fixed_shift(g[:count])/h
    a, d = fixed_affine(g[:count])

    def loss(offset, scale):
        # y is a draw from the conditional sign law given the first magnitudes.
        x1 = (y1+offset)/scale
        x2 = (y2+offset)/scale
        return 0.5*(abs(x1-y)+abs(x2-y)-abs(x1-x2))

    base = loss(0, 1)
    quartic = loss(first, 1)
    both = loss(d, 1)
    affine = loss(d, a)
    return np.stack((base-quartic, quartic-both, both-affine, base-affine), axis=1)


def experiment():
    rng = np.random.default_rng(413798)
    for n, p, count in [(16, 8, 400000), (32, 16, 180000), (16, 32, 180000),
                        (64, 32, 60000), (96, 48, 18000)]:
        sums = np.zeros(4)
        squares = np.zeros(4)
        for start in range(0, count, 200):
            values = trial(rng, n, p, min(count-start, 200))
            sums += values.sum(0)
            squares += (values**2).sum(0)
        mean = sums/count
        se = np.sqrt((squares-count*mean**2)/(count*(count-1)))
        print(n, p, count, *(f"{m*1e6:.2f} ({s*1e6:.2f})"
                             for m, s in zip(mean, se)), flush=True)


if __name__ == "__main__":
    experiment()
