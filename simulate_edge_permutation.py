"""Mean slopes in edge-permutation.md via two different estimators."""
from math import comb, sqrt

import numpy as np

from edge_permutation import cosine_variance


def probe(u):
    """Return integrated gradient, score times gain scale, top root."""
    n, p = u.shape[-2:]
    gram = u.swapaxes(-1, -2) @ u
    vals, vecs = np.linalg.eigh(gram)
    top = vals[..., -1]
    z = vecs[..., -1]*np.sqrt(top)[..., None]
    off = gram-np.eye(p)
    sq = off**2
    v = sqrt(comb(p, 2)*cosine_variance(n))
    q = ((sq*(sq-6/(n+4))).sum((-1, -2))/2
         + comb(p, 2)*3/((n+2)*(n+4)))/v
    # Tangent perturbation induced by the top eigenvalue gradient.
    delta = (2*z[..., None, :]*z[..., :, None]
             - off*(z[..., None, :]**2+z[..., :, None]**2))
    deriv = (4*off*(sq-3/(n+4))*delta).sum((-1, -2))/v
    gamma = p/n
    scale = n**2*gamma**1.5/(4*sqrt(3)*(1+sqrt(gamma))**2)
    return np.stack((scale*deriv/(8*(n+2)), scale*q, top), axis=-1)


def run():
    rng = np.random.default_rng(1284672)
    print("shape count | derivative ratio (SE) | direct minus derivative (SE)")
    for n, p, count in [(16, 8, 96000), (32, 16, 64000), (64, 32, 32000),
                        (128, 64, 16000), (256, 128, 4096), (512, 256, 1024),
                        (64, 64, 8000), (32, 64, 8000)]:
        batch = min(512, 1400000//(n*p))
        parts = []
        for start in range(0, count, batch):
            x = rng.standard_normal((min(batch, count-start), n, p))
            parts.append(probe(x/np.linalg.norm(x, axis=1, keepdims=True)))
        g, q, y = np.concatenate(parts).T
        delta = count/(count-1)*(q-q.mean())*(y-y.mean())-g

        def summary(v):
            return f"{v.mean():.5f} ({v.std(ddof=1)/sqrt(count):.5f})"

        print(f"{n}x{p} {count} | {summary(g)} | {summary(delta)}", flush=True)


if __name__ == "__main__":
    run()
