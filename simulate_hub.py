"""Compare scans under an unknown, variance-matched dominant coordinate."""
import math

import numpy as np

from hub import reference, scores


def simulate(n=256, p=128, theta=5., trials=2000, draws=3999):
    rng = np.random.default_rng(171833)
    ref = np.sort(reference(n, p, rng=rng, draws=draws), axis=0)
    print("n p trials refs", n, p, trials, draws)
    print("k, R, delta, rejection counts (combined, pair, quadratic)")
    for k, r in [(0, 0.), (1, 4.5), (3, 6.25), (16, 7.25), (p-1, 7.25)]:
        # Solve R^2 = n theta^2 delta (1-delta)/(1+theta(1-delta)).
        z = r**2/(n*theta**2)
        b = 1+theta*z
        delta = 2*z*(1+theta)/(b+math.sqrt(b*b-4*z*(1+theta)))
        loading = np.zeros(p)
        if k:
            loading[0] = np.sqrt(theta*(1-delta))
            loading[1:k+1] = np.sqrt(theta*delta/k)
        scale = np.sqrt(1+loading**2)
        out = np.zeros(3, dtype=int)
        for _ in range(trials):
            # Statistics are invariant under permutations and column sign changes.
            x = rng.standard_normal((n, p))
            x += rng.standard_normal((n, 1))*loading
            values = scores(x/scale)
            out += (1+(ref >= values).sum(axis=0))/(draws+1) <= .05
        print(k, r, round(delta, 6), out.tolist(), flush=True)


if __name__ == "__main__":
    simulate()
