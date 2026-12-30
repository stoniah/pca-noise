"""Threshold probes of the actual CDF shift in edge-density.md. Requires NumPy."""
from math import comb, sqrt

import numpy as np

from edge_signs import edge, modifiers


def run(n, p, pairs, batch=48):
    """Pairs are independent. Reverse the roles within each pair, then average."""
    rng = np.random.default_rng(591018 + 1000*n + p)
    b, h = edge(n, p)
    m = 2*b*sqrt(p/n)
    coef = m/(h*sqrt((n-1)*comb(p, 2)))
    root_r = sqrt(2/(n+2))
    probes = np.array([-2., -1., 0.])
    records = []
    for first in range(0, pairs, batch):
        size = min(batch, pairs-first)
        x = rng.standard_normal((size, 2, n, p))
        z, _ = modifiers(x)
        x /= np.linalg.norm(x, axis=-2, keepdims=True)
        a = x.swapaxes(-1, -2) @ x if p <= n else x @ x.swapaxes(-1, -2)
        top = (np.linalg.eigvalsh(a)[..., -1]-b)/h
        tr2 = (a*a).sum(axis=(-1, -2))
        s = (tr2-p-p*(p-1)/n)*n/(2*sqrt(comb(p, 2)))*sqrt((n+2)/(2*(n-1)))
        # E[Z | Gram] = sqrt(r) S. Center the indicator by a fixed constant
        # to reduce variance. No density estimate or conditional draws.
        below = (top[..., None] <= probes).astype(float)
        actual = -root_r*s[..., None]*(below-.5)
        other = z[:, ::-1, None]  # independent of the current spectrum
        moved = top[..., None]+coef*other
        predicted = other*(below-(moved <= probes))
        records.append(np.stack([actual, predicted], axis=-1).mean(axis=1))

    values = np.concatenate(records)
    for probe, block in zip(probes, values.transpose(1, 0, 2)):
        a, t = block.mean(axis=0)
        diff = block[:, 0]-block[:, 1]
        print(n, p, pairs, int(probe),
              *(f"{v:.6f}" for v in (a, t, a-t, diff.std(ddof=1)/sqrt(pairs))),
              flush=True)


if __name__ == "__main__":
    print("n p independent_pairs x observed translated difference paired_se")
    for design in [(24, 12, 40000), (64, 32, 18000), (128, 64, 9000),
                   (48, 48, 14000), (40, 60, 14000)]:
        run(*design)
