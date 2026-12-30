"""Exact checks for replicates.md and small-samples.md. NumPy optional."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial

from check_overlap import det, mul, signs, transpose


def block(s):
    # delta = 1/4. Calculate det(I - delta^2 XY^T/s^2) at integer scale.
    scale = 16*s*s
    hist = Counter()
    for x in signs(s, True):
        for y in signs(s, False):
            a = mul(x, transpose(y))
            d = det([[scale*(i == j)-e for j, e in enumerate(row)]
                     for i, row in enumerate(a)])
            assert d > 0
            hist[d] += 1
    count = sum(hist.values())
    assert sum(d*w for d, w in hist.items()) == scale**s*count
    for k in (2, 3, 4, 8, 8*s):
        moment = sum(w*Q(scale**s, d)**k for d, w in hist.items())/count
        # The proof gives log moment <= 16 k^2 delta^4/s^2.
        bound = Q(k*k, 16*s*s)
        assert 1 < moment <= sum(bound**j / factorial(j) for j in range(9))
    print("determinant identity and likelihood moments", s, count, float(moment))


def outcome(words, moments):
    # State 0 contributes 1-p, sign b contributes (p+b*t)/2.
    terms = {(0, 0): Q(1)}
    for b in words:
        new = Counter()
        for (i, j), val in terms.items():
            if b == 0:
                new[i, j] += val
                new[i+1, j] -= val
            else:
                new[i+1, j] += val/2
                new[i, j+1] += b*val/2
        terms = new
    return sum(val*moments(i, j) for (i, j), val in terms.items())


def table(k, moments):
    values = [outcome(word, moments) for word in product((-1, 0, 1), repeat=k)]
    assert min(values) >= 0 and sum(values) == 1
    return values


def symmetric_moment(m, s2, i):
    return sum(comb(i, j)*m**(i-j)*s2**(j//2) for j in range(0, i+1, 2))


def compare(k, left, right, gap):
    assert table(k, left) == table(k, right)
    assert table(k+1, left) != table(k+1, right)

    def variance_mean(f):
        return f(1, 0)-f(0, 2)

    def variance_spread(f):
        return f(2, 0)-2*f(1, 2)+f(0, 4)-variance_mean(f)**2

    assert variance_mean(left) == variance_mean(right)
    assert variance_spread(left) == 0 and variance_spread(right) == gap > 0


def mixtures(q):
    z = q/2
    rho = z*z/(1-q)
    m, s2 = q+z*z, (1-q)*z*z-z**4
    assert (m-z)**2 >= s2 and (1-m)**2 >= s2

    def sparse(i, j):
        if j % 2:
            return 0
        return (1-rho)*q**i*(j == 0)+rho*(1-q)**(j//2)

    def spread(i, j):
        return 0 if j % 2 else z**j*symmetric_moment(m, s2, i)

    compare(2, sparse, spread, s2)
    d, p = Q(1, 64), Q(1, 4)
    compare(3, lambda i, j: 0 if j % 2 else p**i*(q*d)**(j//2),
            lambda i, j: 0 if j % 2 else p**i*((1-q)*(j == 0)+q*d**(j//2)),
            q*(1-q)*d*d)
    compare(1, lambda i, j: p**i*(j == 0),
            lambda i, j: symmetric_moment(p, q*q, i)*(j == 0), q*q)


def numerical():
    import numpy as np
    from replicates import ReplicateNoise, raw_few
    rng = np.random.default_rng(1284)
    for n, r in ((5, 5), (11, 4), (32, 3)):
        u = np.eye(n) if n == r else np.vstack((np.linalg.qr(
            rng.normal(size=(n-1, r)))[0], np.zeros(r)))
        p = u @ u.T
        for k, known in ((2, True), (5, True), (4, False), (9, False)):
            test = ReplicateNoise(u, k, zero_mean=known)
            y = u @ rng.normal(size=(r, k))
            theta, h, mean = test.estimates(y)
            x = y if known else (y[:, :2*test.t:2]-y[:, 1:2*test.t:2])/np.sqrt(2)
            keep = np.diag(p) > 0
            a = p[keep][:, keep]**2
            penalty = test.rate*np.diag(np.diag(p)[keep])
            w = x[keep]**2
            gram = (1+test.rate)*w.T @ np.linalg.solve(a+penalty, w)/r
            diag = (x*x).sum(axis=0)/r
            off = ~np.eye(test.t, dtype=bool)
            assert np.allclose((theta, h, mean), (gram[off].mean(),
                               (gram-np.outer(diag, diag))[off].mean(), diag.mean()))
            if not known:
                assert np.allclose(test.estimates(3*y+u[:, :1]), (81*theta, 81*h, 9*mean))
            refs = u @ np.random.default_rng(87).normal(size=(77, r, k))
            count = np.sum(test.score(refs) >= test.score(y))
            assert test.gaussian_pvalue(y, rng=np.random.default_rng(87), draws=77) == (1+count)/78
            g = np.random.default_rng(385).normal(size=(91, r, test.t))
            w = (u @ g)*(np.linalg.norm(x, axis=0)/np.linalg.norm(g, axis=1))[:, None, :]
            # Encode the rotated contrasts back as actual replicate pairs.
            ref = np.zeros((91, n, k))
            if known:
                ref = w
            else:
                ref[..., :2*test.t:2] = w*np.sqrt(2)
            vals = test.estimates(ref)[1]
            actual = test.rotation_pvalue(np.stack([y, 2*y]), rng=np.random.default_rng(385), draws=91)
            assert np.all(actual == (1+np.sum(vals >= h))/92)
    y = rng.normal(size=(33, 3))
    assert np.isclose(raw_few(y)[0], np.clip(np.mean((y[:, 0]-y[:, 1])**2*y[:, 2]**2/2),
                                              .25, 2.25))
    assert raw_few(y[:, :2])[0] >= .25
    print("Direct pair sums, scale, translations, zero rows and reference ranks passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled")
    for s in (1, 2, 3):
        block(s)
    for i in range(8, 104):
        mixtures(Q(1, i))
    print("288 matched mixtures, variance gaps and first distinguishing sample passed")
