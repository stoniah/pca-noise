"""Binomial-Gaussian convolutions for the sharpness example in smoothing.md."""
from itertools import product
from math import exp, log, pi, sin, sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr
from scipy.stats import binom, norm

weights = {1.: 1/9, -.5: 4/9, .25: 4/9}


def experiment(target, amplitude, level=.05):
    z = norm.ppf(1-level/2)
    # Choose the even number of background rows near a positive lattice peak.
    k = round((z*sqrt(target)-.5)/2)
    n = 2*round(((2*k+.5)/z)**2/2)
    sigma = amplitude*sqrt(log(n+2))
    t = z*sqrt(n+sigma**2)
    left = int((n+t)/2)-25
    right = left+51
    j = np.arange(left, right)
    # Anchor the sum at the central binomial probability by its log asymptotic,
    # then use ratios up to the evaluation window. This avoids large log-gamma
    # differences near the center. Compute the CDF by symmetry.
    mid = n//2
    ell = np.arange(1, right-mid)
    mass0 = exp(-1/(4*n)+1/(192*mid**3))/sqrt(pi*mid)
    pmf = mass0*np.cumprod((mid+1-ell)/(mid+ell))
    mass = pmf[left-mid-1:]
    above = .5-.5*mass0-pmf.sum()
    if n < 100000:
        assert abs(binom.sf(right-1, n, .5)-above) < 1.e-10

    def tail(x):
        return above+mass @ ndtr((2*j-n-x)/sigma)

    rejection = 0.
    for a, b in product(weights, repeat=2):
        def error(q):
            return .5*sum(tail(q-e*a-f*b) for e, f in product((-1, 1), repeat=2))-level
        cut = brentq(error, t-3, t+3, xtol=1.e-12)
        rejection += weights[a]*weights[b]*(tail(cut-a-b)+tail(cut+a+b))
    h = sum(p*sin(pi*x) for x, p in weights.items())
    rate = exp(-.5*pi**2*sigma**2)/sqrt(n)
    limit = 4*norm.pdf(z)*h*h/pi
    print(n, amplitude, "error", f"{rejection-level:.10g}", "scaled",
          f"{(rejection-level)/rate:.8g}", "prediction", f"{limit*sin(pi*t):.8g}")
    return (rejection-level)/rate, limit


if __name__ == "__main__":
    for amplitude in (.12, .2, 1/pi):
        for size in (10000, 1000000, 100000000):
            ratio, limit = experiment(size, amplitude)
        if amplitude >= .2:
            assert abs(ratio-limit) < .02*limit
