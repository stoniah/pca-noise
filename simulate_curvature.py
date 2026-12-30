"""Two estimates of the fourth-pair slope of the squared centered largest root."""
from math import comb, sqrt

import numpy as np

from edge_permutation import cosine_variance
from simulate_edge_permutation import probe


def experiment(n, p, count, rng):
    blocks = []
    for first in range(0, count, 512):
        x = rng.normal(size=(min(512, count-first), n, p))
        x /= np.linalg.norm(x, axis=1, keepdims=True)
        blocks.append(probe(x))
    gradient, pair, top = np.concatenate(blocks).T
    g = p/n
    b = (1+sqrt(g))**2
    # Undo the mean normalization used by the earlier experiment.
    factor = 4*sqrt(3)*b/(n*n*g**1.5)
    gradient *= factor
    pair *= factor
    predicted = 4*sqrt(comb(p, 2)*cosine_variance(n))*b*b/(n*n*g**3)
    y = top-top.mean()
    # Direct third joint cumulant and twice the covariance with the derivative.
    q = pair-pair.mean()
    u = gradient-gradient.mean()
    direct = count**2/((count-1)*(count-2))*(q*y*y).mean()
    ibp = 2*count/(count-1)*(u*y).mean()
    direct_if = q*(y*y-(y*y).mean())-2*(q*y).mean()*y
    ibp_if = 2*u*y
    for value, influence in ((ibp, ibp_if), (direct-ibp, direct_if-ibp_if)):
        yield f"{value/predicted:.6f} ({influence.std(ddof=1)/sqrt(count)/predicted:.6f})"


if __name__ == "__main__":
    rng = np.random.default_rng(11679062)
    print("n p N   IBP ratio (SE)    direct minus IBP (SE)")
    for n, p, count in [(8, 4, 262144), (16, 8, 262144), (32, 16, 65536),
                        (64, 32, 32768), (128, 64, 8192), (32, 32, 16384), (16, 32, 16384)]:
        print(n, p, count, *experiment(n, p, count, rng), flush=True)
