"""Direct Gaussian experiment, including the dependence of fitted and observed edges."""
from statistics import NormalDist
from time import perf_counter

import numpy as np
from scipy.linalg import eigvalsh

from dpa import conditional_pvalue, edge, isolated_cutoff, quantile_edge


def trial(n, p, theta, leakage, rng):
    # Dense background part of a nearly coordinate-aligned factor.
    x = rng.standard_normal((n, p))
    score = np.sqrt(theta)*rng.standard_normal((n, 1))
    v = np.full(p, np.sqrt(leakage/(p-1)))
    v[0] = np.sqrt(1-leakage)
    x += score*v
    gram = x.T @ x / n
    t = gram.diagonal().copy()
    star = n*((gram[0, 1:]**2/t[1:]).sum()/t[0])
    full = edge(t, n)[0]
    thin = quantile_edge(t, n)
    try:
        fixed = isolated_cutoff(t, n, fitted_edge=full)
    except ValueError:
        fixed = np.inf  # Count unusable fits separately.
    lam = eigvalsh(gram, subset_by_index=[p-1, p-1], check_finite=False,
                   overwrite_a=True)[0]
    return lam, full, thin, fixed, star, t[0], t[1:].sum()


def run(n=256, p=256, reps=2000):
    rng = np.random.default_rng(349812)
    reference = np.random.default_rng(121837)
    normal = NormalDist()
    z = normal.inv_cdf(.95)
    q = p-1
    # Limit-normal cutoff. Null beta moments give an optional finite correction.
    cutoff = q+z*np.sqrt(2*q*(n-1)/(n+2))
    print("n p trials", n, p, reps)
    print("theta leakage full thin corrected corr conditional unavailable mean(lambda,full,thin)")
    for theta, c in ((0., 0.), (1., 0.), (2., 0.), (2., 2.1)):
        start = perf_counter()
        delta = c/np.sqrt(n)
        vals = [trial(n, p, theta, delta, rng) for _ in range(reps)]
        lam, full, thin, fixed, star, s, energy = np.array(vals).T
        conditional = sum(conditional_pvalue(n, p, a, b, y, rng=reference, draws=199) <= .05
                          for a, b, y in zip(s, energy, lam))
        print(theta, delta, sum(lam > full), sum(lam > thin),
              sum(lam > fixed) if theta > 1 else "-",
              sum(star > cutoff), conditional, sum(~np.isfinite(fixed)) if theta > 1 else "-",
              np.round([lam.mean(), full.mean(), thin.mean()], 5),
              round(perf_counter()-start, 1), "s", flush=True)


if __name__ == "__main__":
    run()
