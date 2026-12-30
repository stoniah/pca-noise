"""Fresh identity-design trials for tradeoff.md. NumPy only."""
from math import sqrt

import numpy as np

from tradeoff import adaptive_overlap, decision


def experiment(n, label, seed, trials=16000):
    data_seed, test_seed = np.random.SeedSequence(seed).spawn(2)
    data = np.random.default_rng(data_seed)
    counts, estimates = [], []
    for i, sub in enumerate(test_seed.spawn(trials//128)):
        shape = (128, 2, n)
        if label == "exp":
            y = data.exponential(size=shape)-1
        else:
            y = data.normal(size=shape)
        if label == "local":
            y[:, :, 0] += n**.25
        if label == "dense":
            y += n**(-.25)
        if label == "unequal":
            y *= np.where(np.arange(n) % 2, sqrt(1.5), sqrt(.5))
        x, y = y[:, 0], y[:, 1]
        # Share the jitter and auxiliary uniform to compare rules.
        reject, base, energy, extra, v = decision(x, y, rng=np.random.default_rng(sub),
                                                 details=True)
        other = decision(x, y, rng=np.random.default_rng(sub), homogeneous=True)
        counts.append(np.stack((reject, base, energy, extra, other), axis=1))
        estimates.append(np.stack((np.mean((x*y)**2, axis=1), v, adaptive_overlap(x, y)), axis=1))
    print(n, label, np.vstack(counts).sum(axis=0),
          np.round(np.vstack(estimates).mean(axis=0), 5), flush=True)


if __name__ == "__main__":
    print("16000 trials. General, main comparison, energy, fourth check, homogeneous.")
    print("Mean variance estimates: raw, cushioned, adaptive. Homogeneous invalid for unequal.")
    for j, name in enumerate(("gaussian", "exp", "unequal", "local", "dense")):
        for i, n in enumerate((64, 1024, 4096)):
            experiment(n, name, 53000+10*j+i)
