"""Finite-size stress tests for spacing-audit.md. NumPy, single-thread BLAS."""
from math import sqrt

import numpy as np

from edge_signs import edge


def trial(x, jacobian=False):
    """First spacing and pair/triangle speeds for a batch of real matrices."""
    _, n, p = x.shape
    b, h = edge(n, p)
    root = sqrt(p/n)
    powers = np.array([0., 1., 1+b/(2*root)])
    w = x.swapaxes(1, 2) @ x / n
    d = np.diagonal(w, axis1=1, axis2=2)
    s = np.sqrt(d)
    c = w/s[:, :, None]/s[:, None, :]
    lam, omega = np.linalg.eigh(c)
    lam, omega = lam[:, -2:], omega[:, :, -2:]
    r2 = (c*c).sum(2)
    r3 = ((c@c)*c).sum(2)
    m2 = lam*(lam-(r2[:, :, None]*omega**2).sum(1))
    m3 = lam*(lam**2-(r3[:, :, None]*omega**2).sum(1))
    factor = (b/lam[:, :1])**powers
    v = np.diff(lam, axis=1)*factor/h

    def speed(m):
        return np.diff(m, axis=1)*factor/h - powers*v*m[:, :1]/lam[:, :1]

    # The -2/n inside the parentheses matters at finite n.
    u2, u3 = speed(m2), speed(m3-2*(1+p/n-2/n)*m2)
    if not jacobian:
        return v, u2, u3

    y, q = np.linalg.eigh(w)
    z = omega/s[:, :, None]
    top = q[:, :, -2:]
    jac = (z.swapaxes(1, 2)@top)**2
    normal = lam[:, :, None]*((z**2).swapaxes(1, 2) @ (top**2))
    jac -= normal
    # Hold the Gaussian frame and all remaining roots fixed.
    eps = 1.e-5*h
    deriv = []

    def roots(a):
        t = np.sqrt(np.diagonal(a, axis1=1, axis2=2))
        return np.linalg.eigvalsh(a/t[:, :, None]/t[:, None, :])[:, -2:]

    for j in range(2):
        inc = eps*top[:, :, j:j+1]*top[:, None, :, j]
        deriv.append((roots(w+inc)-roots(w-inc))/(2*eps))
    fd = np.stack(deriv, axis=2)
    assert np.max(np.abs(jac-fd)) < 2.e-6
    assert np.max(np.abs(jac+normal-fd)) > 1.e-3
    return (np.max(np.abs(jac-fd)), np.median(np.abs(np.linalg.det(jac)-1)),
            np.min(np.linalg.det(jac)), np.median(np.diff(y[:, -2:])/h))


def experiment(n, p, count, rng):
    print("Jacobian", n, p, "max error, median |det-1|, min det, median gap",
          *trial(rng.normal(size=(96, n, p)), True), flush=True)
    records = []
    left = count
    while left:
        size = min(32, left)
        records.append(trial(rng.normal(size=(size, n, p))))
        left -= size
    v, u2, u3 = (np.concatenate(block) for block in zip(*records))
    b, _ = edge(n, p)
    root = sqrt(p/n)
    print("matrices", count)
    for name, u, target in [
        ("pair", u2, [b+2*root, b, 0]),
        ("triangle", u3, [4*b*root+3*p/n, 4*b*root, 2.5*b*root])
    ]:
        ratio = u.mean(0)/v.mean(0)
        err = (u-v*ratio).std(0, ddof=1)/sqrt(count)/v.mean(0)
        print(name, ratio, "SE", err, "target", np.asarray(target), flush=True)


if __name__ == "__main__":
    np.set_printoptions(precision=5)
    gen = np.random.default_rng(202612314)
    for case in [(24, 24, 12000), (64, 64, 8000), (128, 128, 4000),
                 (96, 48, 6000), (48, 96, 5000), (256, 256, 1200)]:
        experiment(*case, gen)
