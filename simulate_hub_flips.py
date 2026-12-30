"""Pair the two calibrations of the same adaptive scan on actual matrices."""
from math import log, sqrt

import numpy as np

from hub import pvalue, signflip_pvalue


def experiment(n=80, p=40, trials=500, draws=39, theta=5.):
    data = np.random.default_rng(4137)
    signs = np.random.default_rng(709)
    spheres = np.random.default_rng(165)
    b = sqrt(2*log(p))
    print("n p trials draws", n, p, trials, draws)
    for name, k, r in [("null", 0, 0), ("profile", 0, 0), ("one", 1, sqrt(2)*b),
                       ("two", 2, sqrt(3)*b),
                       ("dense", p-1, sqrt((p-1)*np.arccosh(1+b*b/(p-1))))]:
        loading = np.zeros(p)
        if k:
            w = r*r/(n*theta**2)
            delta = 2*w*(1+theta)/(1+w*theta+sqrt((1+w*theta)**2-4*w*(1+theta)))
            loading[0] = sqrt(theta*(1-delta))
            loading[1:k+1] = sqrt(theta*delta/k)
        table = np.zeros((2, 2), int)
        for _ in range(trials):
            x = data.normal(size=(n, p))+data.normal(size=(n, 1))*loading
            if name == "profile":
                x[:n//4] *= 3.
            a = signflip_pvalue(x, rng=signs, draws=draws)
            g = pvalue(x, rng=spheres, draws=draws)
            table[int(a <= .05), int(g <= .05)] += 1
        print(name, round(r, 4), table.tolist(), flush=True)


if __name__ == "__main__":
    experiment()
