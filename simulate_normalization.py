"""Paired Gaussian vs unit-column edge experiment in edge-normalization.md."""
import numpy as np


def root(x):
    y = x if x.shape[-2] >= x.shape[-1] else x.swapaxes(-1, -2)
    return np.linalg.eigvalsh(y.swapaxes(-1, -2) @ y)[:, -1]


def paired(n, p, count, rng):
    blocks = []
    for first in range(0, count, 256):
        x = rng.normal(size=(min(256, count-first), n, p))
        raw = root(x)/n
        x /= np.linalg.norm(x, axis=1, keepdims=True)
        blocks.append(np.stack((raw, root(x))))
    raw, normalized = np.concatenate(blocks, axis=1)
    g = p/n
    b = (1+np.sqrt(g))**2
    displacement = 2*b/(n*np.sqrt(g))
    central = b-1.25*b**(2/3)*g**(-1/6)*n**(-2/3)
    # Differences are correlation CDF minus reference CDF, in percentage points.
    def difference(x, shift):
        return 100*((normalized <= x).astype(float)-(raw <= x+shift))

    def estimate(v, digits):
        return f"{v.mean():.{digits}f} ({v.std(ddof=1)/np.sqrt(count):.{digits}f})"
    yield estimate((raw-normalized)/displacement, 4)
    for x in (central, b):
        for shift in (0, displacement):
            yield estimate(difference(x, shift), 2)


if __name__ == "__main__":
    rng = np.random.default_rng(8559202)
    print("n p N   mean ratio (SE)   x=-1.25 raw, shifted   x=0 raw, shifted")
    for n, p, count in [(16, 8, 262144), (32, 16, 131072), (64, 32, 65536),
                        (128, 64, 32768), (256, 128, 8192), (64, 64, 32768),
                        (32, 64, 65536), (64, 4, 65536)]:
        print(n, p, count, *paired(n, p, count, rng), flush=True)
