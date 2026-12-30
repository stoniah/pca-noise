"""Direct small Gaussian likelihood averages and a Poisson check. Requires NumPy."""
from math import erf, exp, log, log1p, pi, sqrt

import numpy as np

from folded_negative import row


def summary(label, loss):
    print(label, f"TV {loss.mean():.6f}  SE {loss.std(ddof=1)/sqrt(loss.size):.6f}")


def gaussian(rng, p, n, size):
    """Average all sign mixtures in one row explicitly, then form iid products."""
    count = 2**(p-1)
    lam = (n/count)**2
    r = (1-lam)/(p-1)
    shifts = np.arange(p)
    patterns = 1.-2.*((np.arange(count)[:, None] >> shifts) & 1)
    basis = patterns.T/sqrt(p)
    out = []
    norm = -.5*((p-1)*log1p(r)+log(lam))-log(count)
    for start in range(0, n*size, 256):
        x = rng.standard_normal((min(n*size-start, 256), p))
        arg = x @ basis
        np.square(arg, out=arg)
        arg *= -.5*(1/lam-1/(1+r))
        top = arg.max(axis=1)
        arg -= top[:, None]
        np.exp(arg, out=arg)
        radial = .5*r/(1+r)*(x*x).sum(axis=1)
        out.append(norm+radial+top+np.log(arg.sum(axis=1)))
    log_l = np.concatenate(out)
    loss = -np.expm1(np.minimum(0., log_l.reshape(-1, n).sum(axis=1)))
    known = row(p, lam)
    for vals, center in ((np.exp(log_l), 1.), (np.expm1(log_l)**2, float(known.chi2))):
        assert abs(vals.mean()-center) < 7*vals.std(ddof=1)/sqrt(vals.size)
    summary(f"p={p}, n={n}, samples={size}", loss)
    if n > 1:
        print(f"  pair curve {erf(sqrt(n*float(known.pairs)/8)):.6f}",
              f"corrected curve {known.many_row_curve(n):.6f}")


def poisson(rng, size):
    """Limiting one-row likelihood at M sqrt(lambda) = 1. Truncate at 10."""
    end = 10.
    counts = rng.poisson(sqrt(2/pi)*end, size=size)
    groups = np.repeat(np.arange(size), counts)
    y = rng.uniform(0., end, size=groups.size)
    shot = np.bincount(groups, weights=np.exp(-y*y/2), minlength=size)
    summary(f"Poisson, samples={size}", np.maximum(0., 1-shot))
    print("  omitted expected likelihood at most", sqrt(2/pi)*exp(-end**2/2)/end)
    assert abs(shot.mean()-1) < 6*shot.std(ddof=1)/sqrt(size)
    print("  shot variance (sample, target)", shot.var(ddof=1), 1/sqrt(2))


if __name__ == "__main__":
    rng = np.random.default_rng(907713)
    for p in (8, 10, 12):
        gaussian(rng, p, 1, 65536)
        gaussian(rng, p, p, 16384)
    poisson(rng, 262144)
    print("growing-row limit", erf(sqrt(1/(8*sqrt(2)))))
