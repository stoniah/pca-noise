"""Seeded cross-checks of the fixed-dimensional calibration note (NumPy)."""
import numpy as np


def squares(x):
    return np.linalg.eigvalsh(x.swapaxes(-1, -2) @ x)[..., -1]


def draw_data(rng, mode, size, n):
    if mode == "gaussian":
        return rng.standard_normal((size, n, 2)) * [np.sqrt(10), 1.]
    if mode == "jumps":
        # The rare value contributes a nonvanishing jump to the normalized
        # diagonal. The fourth moments stay bounded as n grows.
        event = rng.random((size, n, 3)) < 1 / n
        return rng.standard_normal(event.shape) + (event - 1/n) * n**.25
    # Mean-zero continuous skewed noise. No exact tie from lattice sampling.
    x = rng.exponential(size=(size, n, 3)) - 1
    if mode == "local":
        x[..., 0] *= np.sqrt(1 + 3 / np.sqrt(n))
    if mode == "gap":
        x[..., 0] *= 3
    return x


def compare(rng, mode, n, reps, draws=19, batch=50):
    counts = np.zeros(3, dtype=int)
    for start in range(0, reps, batch):
        size = min(batch, reps - start)
        raw = draw_data(rng, mode, size, n)
        x = raw - raw.mean(axis=1, keepdims=True)
        obs = squares(x)
        flips = rng.integers(2, size=(size, draws, *x.shape[1:]), dtype=np.int8)
        refs = x[:, None] * (2 * flips - 1)
        counts[0] += (obs > squares(refs).max(axis=1)).sum()
        refs -= refs.mean(axis=2, keepdims=True)
        counts[1] += (obs > squares(refs).max(axis=1)).sum()
        lengths = np.linalg.norm(x, axis=1)
        refs *= (lengths[:, None] / np.linalg.norm(refs, axis=2))[:, :, None, :]
        counts[2] += (obs > squares(refs).max(axis=1)).sum()
    return counts


def gaussian_limit(rng, reps, draws=19):
    z = rng.standard_normal((reps, 1 + 2 * draws))**2
    return np.mean(z[:, 0] > (z[:, 1:1+draws] - 9 * z[:, 1+draws:]).max(axis=1))


if __name__ == "__main__":
    rng = np.random.default_rng(20261230)
    reps = 5000
    print("NumPy", np.__version__, "trials", reps, "reference draws", 19)
    print("mode       n    once   twice   restored (counts)")
    for mode in ("gaussian", "tie", "local", "gap", "jumps"):
        for n in (64, 512):
            once, twice, restored = compare(rng, mode, n, reps)
            print(f"{mode:9} {n:4}   {once:4}   {twice:4}   {restored:4}")
    print("two-column limiting rejection probability, simulated with 200000 trials",
          gaussian_limit(rng, 200000))
