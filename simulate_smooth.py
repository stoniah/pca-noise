"""Independent calibration study of the two-column identity design."""
import numpy as np
from scipy.stats import norm

from factor import capped_square
from smooth import pvalues, screen


def experiment(n, label, seed, trials=20000, draws=199):
    data_seed, sign_seed = np.random.SeedSequence(seed).spawn(2)
    rng = np.random.default_rng(data_seed)
    ref = np.random.default_rng(sign_seed)
    counts = np.zeros(5, dtype=int)
    for start in range(0, trials, 128):
        shape = (min(128, trials-start), 2, n)
        if label == "gaussian":
            data = rng.standard_normal(shape)
        elif label == "exponential":
            data = rng.exponential(size=shape)-1
        elif label == "student5":
            data = np.sqrt(.6)*rng.standard_t(5, size=shape)
        else:
            raise ValueError(label)
        x, y = data[:, 0], data[:, 1]
        # Independent check of the rule in design.md on the identity.
        squares = data**2/n
        old_guard = np.any((squares.sum(axis=2) > 2.5) |
                           ((squares**2).sum(axis=2) > (3/n)**(1/12)), axis=1)
        v = np.clip(np.mean(capped_square(x, 3)*capped_square(y, 3), axis=1), .25, 2.25)
        s = abs((x*y).sum(axis=1))
        old = old_guard | (s > norm.ppf(.975)*np.sqrt(n*v))
        normal = s > norm.ppf(.975)*np.sqrt(np.sum((x*y)**2, axis=1))
        raw = pvalues(x, y, rng=ref, b=1.5, draws=draws) <= .05
        guard = screen(x, y, 1.5)
        counts += np.sum([old, normal, raw, guard, raw | guard], axis=1)
    print(label, n, trials, counts, flush=True)


if __name__ == "__main__":
    print("noise, rank, trials, previous rule, self-normalized normal, smoothed, guard, union")
    for j, label in enumerate(("gaussian", "exponential", "student5")):
        for i, n in enumerate((64, 1024)):
            experiment(n, label, 30300+10*j+i)
