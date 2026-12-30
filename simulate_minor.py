"""Coupled Wishart corner check for edge-minor.md. NumPy only."""
import numpy as np


def probe(n, p, count, rng):
    assert n >= p >= 2
    g = p/n
    b = (1+np.sqrt(g))**2
    h = b**(2/3)*g**(-1/6)*n**(-2/3)
    c = np.sqrt(g)/(1+np.sqrt(g))
    tau = 1/(n*h*c)
    blocks = []
    for first in range(0, count, 256):
        x = rng.normal(size=(min(256, count-first), n, p))
        gram = (x.swapaxes(-1, -2) @ x)/n
        w = np.linalg.eigvalsh(gram)
        full = w[:, -1]
        sub = np.linalg.eigvalsh(gram[:, :-1, :-1])[:, -1]
        blocks.append(np.stack((c*n*(full-sub), (full-b)/h, (full-w[:, -2])/h)))
    change, Y, gap = np.concatenate(blocks, axis=1)
    # MLE centering with Bessel correction for covariance and variance.
    q = change-change.mean()
    multiplier = count/(count-1)
    y = (Y-Y.mean())/tau
    # Covariances at the two endpoints, second sign reversed.
    def summary(v):
        return f"{v.mean():.4f} ({v.std(ddof=1)/np.sqrt(count):.4f})"
    yield summary(change)
    yield summary(multiplier*q*y)
    yield summary(multiplier*q*(q-y))
    num = np.sum(gap < 0.25)
    denom = np.sum(gap < 0.5)
    yield f"{num}/{denom}"


if __name__ == "__main__":
    rng = np.random.default_rng(74696216)
    print("n p N    mean B (SE)    upper (SE)      lower (SE)     gap counts")
    for n, p, count in [(16, 8, 262144), (32, 16, 131072), (64, 32, 65536),
                        (128, 64, 32768), (256, 128, 8192), (63, 63, 32768),
                        (64, 63, 32768), (64, 64, 32768)]:
        print(n, p, count, *probe(n, p, count, rng), flush=True)
