"""Paired finite-size diagnostics for joint-shift.md, with two selected roots."""
from math import sqrt

import numpy as np
from scipy.linalg import eigh


def sample(n, p, rng):
    b = (1+sqrt(p/n))**2
    h = b**(2/3)*(p/n)**(-1/6)*n**(-2/3)
    x = rng.normal(size=(n, p))
    w = x.T@x/n
    diag = w.diagonal()
    c = w/np.sqrt(np.outer(diag, diag))
    y, q = eigh(w, subset_by_index=[p-2, p-1], check_finite=False)
    lam = eigh(c, eigvals_only=True, subset_by_index=[p-2, p-1], check_finite=False)
    # SciPy's two selected roots are ascending. Tying them at b removes
    # their values from the statistic of the retained frame and tail.
    d0 = diag+(q*q)@(b-y)
    e = (q*q).T@(d0-1)
    delta = -b*e + 2*b**2/p*sqrt(p/n)/(1+sqrt(p/n))
    common = -2*b/(n*sqrt(p/n))
    gy, gc = (y[1]-y[0])/h, (lam[1]-lam[0])/h
    dg = (delta[1]-delta[0])/h
    witness = np.sign(dg)*(np.arctan(gc)-np.arctan(gy))
    response = abs(dg)/(1+gy**2)
    raw = np.arctan((lam[1]-b)/h)-np.arctan((y[1]-b)/h)
    shifted = np.arctan((lam[1]-b)/h)-np.arctan((y[1]+common-b)/h)
    return ((e[1]-e[0])**2*n*p/8, n**(1/3)*witness, n**(1/3)*response,
            n**(1/3)*raw, n**(1/3)*shifted, np.arctan(gc)-np.arctan(gy),
            float(gy+dg < 0))


def run():
    print("n p N: normalized second moment, signed gap, linear term, "
          "unshifted root, corrected root, raw gap, inversion probability")
    for n, p, count in [(24, 24, 20000), (64, 64, 12000), (128, 128, 6000),
                        (256, 256, 2400), (96, 48, 10000), (48, 96, 10000)]:
        rng = np.random.default_rng([31571, n, p])
        data = np.array([sample(n, p, rng) for _ in range(count)])
        print(n, p, count, *(f"{m:.5f} ({s:.5f})" for m, s in
                            zip(data.mean(0), data.std(0, ddof=1)/sqrt(count))), flush=True)


if __name__ == "__main__":
    run()
