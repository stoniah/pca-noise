"""Direct conditional CDF and integration-by-parts checks for edge-signs.md."""
from math import pi, sqrt

import numpy as np
from scipy.special import ndtr

from edge_signs import edge, leading_shifts, modifiers


def slope(x, y):
    x = x-x.mean()
    c = x @ x
    b = x @ y/c
    error = np.linalg.norm(x*(y-y.mean()-x*b))/c
    return b, error


def references(n, p, outer=600, draws=256):
    # Compare predicted and empirical slopes for a smooth bounded CDF probe.
    rng = np.random.default_rng(41139+100*n+p)
    b, h = edge(n, p)
    rows = []
    for _ in range(outer):
        x = rng.normal(size=(n, p))
        z, y = modifiers(x)
        signs = 2*rng.integers(0, 2, size=(draws, n, p), dtype=np.int8)-1
        g = x*signs
        gram = g.transpose(0, 2, 1) @ g/n
        length = np.sqrt((x*x).mean(axis=0))
        pair = [gram/np.outer(length, length), gram]
        obs = []
        for m in pair:
            t = (np.linalg.eigvalsh(m)[:, -1]-b)/h
            obs.extend([ndtr(-1-t).mean(), np.exp(-.5*(1+t)**2).mean()/sqrt(2*pi)])
        shifts = leading_shifts(x)
        rows.append([z, y, *obs, shifts[0]/h, shifts[1]/h])
    array = np.array(rows)
    for i, name in enumerate(("normalized", "raw")):
        m, se = slope(array[:, i], array[:, 2+2*i])
        scale = np.linalg.norm(array[:, 6+i])/np.linalg.norm(array[:, i])
        predicted = -scale*array[:, 3+2*i].mean()
        print("flips", name, n, p, outer, draws, "slope, se, plug-in",
              *(round(v, 6) for v in (m, se, predicted)), flush=True)


def by_parts(n, p, trials, batch=50):
    rng = np.random.default_rng(31949+100*n+p)
    b, h = edge(n, p)
    size = p*(p-1)/2
    c = sqrt((n+2)/(2*(n-1)))
    terms = []
    for first in range(0, trials, batch):
        x = rng.normal(size=(min(batch, trials-first), n, p))
        u = x/np.linalg.norm(x, axis=1, keepdims=True)
        a = u.transpose(0, 2, 1) @ u
        eig, v = np.linalg.eigh(a)
        lam = eig[:, -1]
        t = -1-(lam-b)/h
        q = ndtr(t)
        dens = np.exp(-.5*t*t)/sqrt(2*pi)
        diag = (a*a).sum(axis=-1)
        m = lam*(lam-(diag*v[:, :, -1]**2).sum(axis=-1))
        s = c*(n*(diag.sum(axis=1)-p)-2*size)/(2*sqrt(size))
        rhs = -c*m*dens/(h*sqrt(size))
        pred = -2*b*dens/(n*h*sqrt(p/n))
        terms.append(np.stack((q, s, rhs, pred), axis=1))
    q, s, rhs, pred = np.concatenate(terms).T
    # Unbiased sample covariance, compared with the sphere gradient integral.
    lhs = (q-q.mean())*s*trials/(trials-1)
    se = (lhs-rhs).std(ddof=1)/sqrt(trials)
    print("by parts", n, p, trials, "cov, gradient, se(diff), plug-in",
          *(round(v, 6) for v in (lhs.mean(), rhs.mean(), se, pred.mean())), flush=True)
    assert abs(lhs.mean()-rhs.mean()) < 6*se


if __name__ == "__main__":
    for dims in [(24, 12, 40000), (64, 32, 18000), (128, 64, 9000), (40, 60, 8000)]:
        by_parts(*dims)
    for dims in [(32, 16), (64, 32), (128, 64, 400, 128)]:
        references(*dims)
