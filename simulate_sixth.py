"""Direct finite-size check of the two monic pair slopes against the top root."""
from math import comb, sqrt

import numpy as np
from scipy.special import eval_gegenbauer


def sample(n, p, count, rng):
    """Use SVD and cosine polynomials only. Return mean ratios and standard errors."""
    pairs = comb(p, 2)
    i, j = np.triu_indices(p, 1)
    g = p/n
    b = (1+sqrt(g))**2
    alpha = (n-2)/2
    dims = [comb(n+d-1, d)-comb(n+d-3, d-2) for d in (4, 6)]
    # The unit pair is sqrt(dim) times the polynomial normalized at 1.
    v6 = ((1-15/(n+8)+45/((n+8)*(n+6))-15/((n+8)*(n+6)*(n+4)))**2 / dims[1])
    scales = [4*sqrt(3)*b/(n*n*g**1.5), 2*sqrt(pairs*v6)*b/(n*g**3.5)]
    blocks = []
    for start in range(0, count, 2048):
        x = rng.normal(size=(min(count-start, 2048), n, p))
        x /= np.linalg.norm(x, axis=1, keepdims=True)
        lam = np.linalg.svd(x, compute_uv=False)[:, 0]**2
        t = (x.transpose(0, 2, 1) @ x)[:, i, j]
        scores = [sqrt(dim/pairs)*eval_gegenbauer(d, alpha, t).sum(axis=1)
                  / eval_gegenbauer(d, alpha, 1) for d, dim in zip((4, 6), dims)]
        blocks.append(np.stack([lam, *scores], axis=1))
    data = np.concatenate(blocks)
    centered = data-data.mean(axis=0)
    ratio = (count/(count-1))*centered[:, :1]*centered[:, 1:]/scales
    return ratio.mean(axis=0), ratio.std(axis=0, ddof=1)/sqrt(count), data[:, 1:].std(axis=0)


if __name__ == "__main__":
    rng = np.random.default_rng(260122027)
    for n, p, size in [(8, 4, 262144), (16, 8, 1048576), (24, 12, 262144), (32, 16, 131072)]:
        mean, se, sd = sample(n, p, size, rng)
        print(n, p, size, " ".join(f"{m:.6f} ({s:.6f})" for m, s in zip(mean, se)),
              "score SD", sd, flush=True)
