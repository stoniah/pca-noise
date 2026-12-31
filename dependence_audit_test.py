"""Direct Gaussian velocity and divergence checks for dependence-audit.md."""
from math import sqrt

import numpy as np

from edge_dependence_test import reference
from edge_signs import edge


def batch(g, check):
    _, n, p = g.shape
    b, h = edge(n, p)
    k = min(n, p)
    w = g.transpose(0, 2, 1) @ g / n
    d = w.diagonal(axis1=1, axis2=2)
    root = np.sqrt(d)
    c = w / root[:, None, :] / root[:, :, None]
    lam, u = np.linalg.eigh(c)
    lam, u = lam[:, -1], u[:, :, -1] / root
    y, v = np.linalg.eigh(w)
    y, v = y[:, -k:], v[:, :, -k:]
    assert b > 6*h and np.all(y > 0)

    # Smooth cutoff, wider than the asymptotic window at these sizes.
    z = (y-b)/(3*h)
    r = np.clip(np.abs(z)-1, 0, 1)
    phi = (1-r)**3 * (1+3*r+6*r*r)
    velocity = h*phi
    derivative = -10*np.sign(z)*r**2*(1-r)**2
    i, j = np.triu_indices(k, 1)
    potential = (abs(n-p)-1)/(2*y) - n/2
    pairs = ((velocity[:, i]-velocity[:, j])/(y[:, i]-y[:, j])).sum(axis=1)
    div = pairs + (derivative + velocity*potential).sum(axis=1)
    coords = np.einsum("bji,bj->bi", v, u)
    first = np.sum(phi*coords**2, axis=1)
    correction = lam * np.einsum("bj,bji,bi->b", u**2, v**2, phi)
    speed = first-correction
    if check:
        # Differentiate the full log-density ratio including the Jacobian,
        # and solve for the new top eigenvalue after normalization.
        def step(dt):
            moved = y + dt*velocity
            z0 = (v*moved[:, None, :]) @ v.transpose(0, 2, 1)
            r0 = np.sqrt(z0.diagonal(axis1=1, axis2=2))
            x0 = (np.linalg.eigvalsh(z0/r0[:, None, :]/r0[:, :, None])[:, -1]-b)/h
            a = (abs(n-p)-1)/2
            terms = (np.log1p(dt*derivative)+a*np.log(moved/y)-dt*velocity*n/2)
            gaps = np.log((moved[:, j]-moved[:, i])/(y[:, j]-y[:, i]))
            return np.stack((x0, terms.sum(axis=1)+gaps.sum(axis=1)))

        t = 0.00005
        diff = np.abs((step(t)-step(-t))/(2*t) - np.stack((speed, div)))
        print("max absolute difference (speed, divergence)", diff.max(axis=1))
        assert np.all(diff < 2e-5)
    return np.stack(((lam-b)/h, speed, div, first, pairs))


def show(x):
    return f"{x.mean():.5f} ({x.std(ddof=1)/sqrt(len(x)):.5f})"


def run():
    score, _, _ = reference(-7.8, 11, 150, 88)
    for n, p, count in ((32, 16, 30000), (32, 32, 24000), (32, 64, 16000),
                        (64, 32, 24000), (128, 64, 10000)):
        rng = np.random.default_rng(20261231+n+1000*p)
        data = [batch(rng.normal(size=(min(64, count-i), n, p)), i == 0)
                for i in range(0, count, 64)]
        x, speed, div, first, pairs = np.hstack(data)
        print(n, p, count, "outside score grid", np.sum((x < -7.7) | (x > 10.9)))
        q = score(np.clip(x, -7.7, 10.9))
        val, grad = np.arctan(x+1.2), 1/(1+(x+1.2)**2)
        print("mean speed and divergence", show(speed), show(div))
        print("IBP, frozen diagonal, omit gaps", show(speed*grad+div*val),
              show(first*grad+div*val), show(speed*grad+(div-pairs)*val))
        event = (x > -1.2).astype(float)
        # Both terms are empirical covariances. The plug-in influence
        # function for a covariance is the centered product minus its mean.
        error = (event-event.mean())*(div-div.mean()+q-q.mean())
        print("event and score error", show(event), show(error))


def replicate():
    # Independent seeds for the cases with largest standardized discrepancies.
    for n, p, count in ((32, 32, 64000), (32, 64, 64000), (64, 32, 64000)):
        rng = np.random.default_rng(19760811 + 100*n + p)
        rows = [batch(rng.normal(size=(64, n, p)), False) for _ in range(count//64)]
        x, speed, div, _, _ = np.hstack(rows)
        val, grad = np.arctan(x+1.2), 1/(1+(x+1.2)**2)
        print("replicate", n, p, count, "IBP", show(speed*grad+div*val))


def square_control():
    # Separate square experiment. Independently solve the raw singular-value
    # problem by SVD and subtract the raw integration-by-parts identity.
    rng = np.random.default_rng(591967)
    n = 32
    b, h = edge(n, n)
    samples = []
    for _ in range(2000):
        g = rng.normal(size=(64, n, n))
        x, speed, div, _, _ = batch(g, False)
        y = (np.linalg.svd(g, compute_uv=False)[:, 0]**2/n - b)/h
        r = np.clip(np.abs(y)/3-1, 0, 1)
        dy = 1 - 10*r**3 + 15*r**4 - 6*r**5
        raw = dy/(1+(y+1.2)**2) + div*np.arctan(y+1.2)
        normalized = speed/(1+(x+1.2)**2) + div*np.arctan(x+1.2)
        samples.append(np.stack((normalized, raw)))
    normalized, raw = np.hstack(samples)
    print("square control", len(raw), "normalized, raw and paired",
          show(normalized), show(raw), show(normalized-raw))


if __name__ == "__main__":
    run()
    replicate()
    square_control()
