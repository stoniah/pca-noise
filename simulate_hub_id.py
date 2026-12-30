"""Direct Gaussian experiment plus a separate two-leaf limiting experiment."""
from math import log, sqrt

import numpy as np

from hub_id import nominate, two_leaf_optimum


def direct(n=256, p=128, theta=5., trials=2000):
    data = np.random.default_rng(59925)
    decisions = np.random.default_rng(9249)
    b = sqrt(2*log(p))
    y, _ = two_leaf_optimum(0.)
    dense = sqrt((p-1)*np.arccosh(1+2*log(p)/(p-1)))
    cases = {"one": [sqrt(2)*b],
             "two equal": [sqrt(1.5)*b]*2,
             "two critical": [sqrt(3*b*b-(b-y)**2), b-y],
             "three equal": [2*b/sqrt(3)]*3,
             "dense": [dense/sqrt(p-1)]*(p-1),
             "one strong": [10.]}
    print("n p trials", n, p, trials)
    for name, mu in cases.items():
        r = np.linalg.norm(mu)
        w = r*r/(n*theta**2)
        d = 2*w*(1+theta)/(1+w*theta+sqrt((1+w*theta)**2-4*w*(1+theta)))
        loading = np.zeros(p)
        loading[0] = sqrt(theta*(1-d))
        loading[1:1+len(mu)] = sqrt(theta*d)*np.array(mu)/r
        scale = np.sqrt(1+loading**2)
        tally = np.zeros(4, int)
        for _ in range(trials):
            x = data.normal(size=(n, p))+data.normal(size=(n, 1))*loading
            perm = data.permutation(p)
            x = (x/scale)[:, perm]
            pair, _ = nominate(x, rng=decisions)
            z = x/np.linalg.norm(x, axis=0)
            gram = (z.T @ z)**2
            np.fill_diagonal(gram, 0)
            benchmark = np.argsort(-gram.sum(axis=1))[:2]
            tally += [perm[pair[0]] == 0, 0 in perm[list(pair)],
                      perm[benchmark[0]] == 0, 0 in perm[benchmark]]
        print(name, round(r, 4), tally.tolist(), flush=True)


def limit(draws=500000):
    rng = np.random.default_rng(43801)
    y, predicted = two_leaf_optimum(0.)
    g1, g2 = rng.standard_normal((2, draws))
    major = sqrt(2)*g1+y
    minor = g2-y
    crossed = major+np.maximum(0., minor) > 0
    success = crossed & ((minor > 0) | (rng.random(draws) < .5))
    print("two-leaf limit, y, predicted, simulation:", y, predicted, success.mean())
    assert abs(success.mean()-predicted) < .004


if __name__ == "__main__":
    limit()
    direct()
