"""Finite-size drift of the first edge spacing, see edge-spacings.md.

Optional. Run with single-threaded BLAS. The ratio of expectations estimates
the relative regression of the conditional mean on L_n. It does not estimate
a transport distance.
"""
from math import comb, sqrt

import numpy as np

from edge_signs import edge


def responses(n, p, count, rng):
    b, h = edge(n, p)
    root = sqrt(p/n)
    powers = np.array([0., 1., 1+b/(2*root)])
    target = b+2*root*(1-powers)
    k = sqrt((n+2)/(2*(n-1)*comb(p, 2)))
    records = []
    while count:
        batch = min(64, count)
        count -= batch
        x = rng.normal(size=(batch, n, p))
        x /= np.linalg.norm(x, axis=1, keepdims=True)
        c = x.swapaxes(1, 2) @ x
        r = (c*c).sum(-1)
        s = k*n/2 * (r.sum(-1)-p*(1+(p-1)/n))
        y, v = np.linalg.eigh(c)
        y = y[:, -2:]
        m = y*(y-(r[:, :, None]*v[:, :, -2:]**2).sum(1))
        gap = (y[:, 1:]-y[:, :1])/h
        factor = (b/y[:, :1])**powers
        value = gap*factor
        speed = factor*np.diff(m)/h - powers*value*m[:, :1]/y[:, :1]
        records.append((value, speed, s[:, None]))
    value, speed, s = (np.concatenate(part) for part in zip(*records))
    mean = value.mean(0)
    ratio = speed.mean(0)/mean
    error = (speed-value*ratio).std(0, ddof=1)/sqrt(len(value))/mean
    # Independent formula for the same population mean. Its variance grows
    # quickly, so use it as a cancellation check only.
    diff = (value-value.mean(0))*s/k*len(value)/(len(value)-1)-speed
    z = diff.mean(0)/diff.std(0, ddof=1)*sqrt(len(value))
    print(n, p, len(value), "slope", ratio, "SE", error, "target", target,
          "IBP discrepancy (approx SEs)", z, flush=True)


if __name__ == "__main__":
    np.set_printoptions(precision=4)
    generator = np.random.default_rng(20261231)
    for case in [(16, 16, 32000), (48, 48, 10000), (128, 128, 3000),
                 (96, 48, 8000), (48, 96, 4000)]:
        responses(*case, generator)
    # Retain the initial 48 by 48 sample above and check its conspicuous
    # direct-score discrepancy on an independent larger batch.
    responses(48, 48, 100000, np.random.default_rng(20270101))
