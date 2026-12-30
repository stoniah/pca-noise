"""Enumerate the conditional two-column comparisons used in orbits.md."""
from itertools import permutations
from math import factorial, sqrt

import numpy as np

from pa_orbits import fourth_moments, pair_terms


def sums(a):
    s = np.zeros(1)
    for t in a:
        s = np.concatenate((s+t, s-t))
    return s


def signs(u, v, cutoff):
    # Count both sides of the interval by symmetry and one sorted lookup.
    n = len(u)
    a = u*v
    b = np.sort(sums(a[:n//2]))
    c = sums(a[n//2:])
    hits = np.searchsorted(b, cutoff-c, side="right").sum()
    # The complementary tail uses a strict inequality even at a tie.
    return 2*hits/(len(b)*len(c))-1


def trial(n, method, reps, seed):
    centered = method == "permutation-even"
    d = n-int(centered)
    rng = np.random.default_rng(seed)
    f, coeff = pair_terms(n, method)
    a = rng.standard_normal((reps, 2, n))
    if centered:
        a -= a.mean(axis=-1, keepdims=True)
    a /= np.linalg.norm(a, axis=-1, keepdims=True)
    u, v = a[:, 0], a[:, 1]
    if centered:
        mu, var = map(float, fourth_moments(n, True))
        leading = coeff*((u**4).sum(axis=1)-mu)*((v**4).sum(axis=1)-mu)/var
        order = np.array(list(permutations(range(n))), dtype=np.int16)
        obs = np.array([np.count_nonzero(np.abs(y[order] @ x) <= 1/sqrt(d))
                        for x, y in zip(u, v)])/factorial(n)
    else:
        h = (n*(u*u*v*v).sum(axis=1)-1)*(n+2)/(2*sqrt(n-1))
        leading = coeff*h
        obs = np.array([signs(x, y, 1/sqrt(d)) for x, y in zip(u, v)])
    err = obs-f
    def rms(x):
        return np.sqrt(np.mean(x*x))
    print(method, n, reps, *(round(z, 8) for z in
          (f, rms(err), abs(coeff), rms(err-leading))), flush=True)


if __name__ == "__main__":
    print("procedure n trials spherical rms exact_leading_rms residual_rms")
    for n, reps in [(8, 4000), (16, 3000), (24, 1500), (32, 500)]:
        trial(n, "sign", reps, 114+n)
    for n, reps in [(6, 8000), (7, 4000), (8, 2000), (9, 500)]:
        trial(n, "permutation-even", reps, 211+n)
