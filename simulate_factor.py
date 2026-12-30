"""Reproduce the local power comparisons and small dense checks in power.md."""
from itertools import product
from math import comb, exp, log, sqrt
from statistics import NormalDist

import numpy as np

from factor import FactorTest, capped_square, log_lr, orbit


def implementation():
    rng = np.random.default_rng(42)
    # A non-coordinate projection with a zero row and a very small leverage.
    a = rng.normal(size=(8, 3))
    a[0] = 0
    a[1] *= 1e-5
    u = np.vstack((np.zeros((1, 3)), np.linalg.qr(a[1:])[0]))
    y = u @ rng.normal(size=(3, 3))
    y += np.array([5., .5, .5])*u[:, :1]
    test = FactorTest(u)
    z, theta = test.edges(y)
    p = u @ u.T
    h = p.diagonal()[1:]
    tau = 3**(-1/6)
    # Alternate formula in unnormalized coordinates.
    weights = (1+tau)*np.linalg.inv(p[1:, 1:]**2+tau*np.diag(h))
    f = h[:, None]*capped_square(y[1:]/np.sqrt(h[:, None]), 3.)
    j, k = np.triu_indices(3, 1)
    var = np.clip((f.T @ weights @ f)[j, k]/3, .25, 2.25)
    assert np.allclose(theta, var)
    assert np.allclose(z, (y.T @ y)[j, k]/np.sqrt(3*var))
    # With all 3 columns active, the full cube and reduced orbit agree.
    def lr(w):
        return sum(exp(sum(a*b*c for a, b, c in zip(w, s[j], s[k])) - 1.5)
                   for s in map(np.array, product((-1, 1), repeat=3)))/8
    assert np.isclose(log(lr(z)), log_lr(z, list(orbit(3, 3)), 1.))
    # Compare against 512 explicit sign matrices. Fixing the first column
    # leaves 64 equally weighted representatives.
    class Bits:
        def __init__(self):
            self.words = np.array(list(product(range(2), repeat=9))).reshape(512, 3, 3)
            self.pos = 0

        def integers(self, high, size, dtype):
            start = self.pos
            self.pos += size[0]
            assert high == 2 and size[1:] == (3, 3)
            return self.words[start:self.pos].astype(dtype)

    t = np.clip(u.T @ y, -3, 3)
    hits = 0
    for word in product((-1, 1), repeat=6):
        w = t.copy()
        w[:, 1:] *= np.reshape(word, (3, 2))
        ref = [np.sum(w[:, l]*w[:, q])/np.linalg.norm(t[:, l]*t[:, q])
               for l, q in zip(j, k)]
        hits += int(lr(ref) >= lr(z))
    assert test.pvalue(y, s=3, c=1.5, rng=Bits(), draws=512,
                       reference="signs") == (1+8*hits)/513
    assert test.pvalue(0*y, s=2, c=.5, rng=rng, draws=131, reference="signs") == 1
    print("Dense inverse, full cube and all 512 sign draws agree, hits", 8*hits)


def pair():
    rng = np.random.default_rng(20261230)
    r = 4096
    limit = max(3., r**(1/12))
    nd = NormalDist()
    z = nd.inv_cdf(.975)

    def power(threshold):
        return nd.cdf(1-threshold)+nd.cdf(-1-threshold)

    print("Two-column Gaussian limits, usual fit and robust fit:",
          power(z*sqrt(2)), power(z))
    for mode in ("null", "one row", "uniform"):
        counts = np.zeros(3, dtype=int)
        for _ in range(125):
            x = rng.normal(size=(2, 64, r))
            if mode == "one row":
                x[:, :, 0] += r**.25
            elif mode == "uniform":
                x += r**(-.25)
            cross = x[0]*x[1]
            score = np.abs(cross.sum(axis=1))/sqrt(r)
            old = np.clip(np.mean(cross**2, axis=1), .25, 2.25)
            f = capped_square(x, limit)
            new = np.clip(np.mean(f[0]*f[1], axis=1), .25, 2.25)
            for i, var in enumerate((old, new, np.ones_like(new))):
                counts[i] += np.count_nonzero(score > z*np.sqrt(var))
        print(mode, "usual fit, robust fit, oracle:", counts.tolist())


def envelope():
    rng = np.random.default_rng(314159)
    m, delta, trials = 4, 1.5, 200000
    j, k = np.triu_indices(m, 1)
    calibrate = rng.normal(size=(trials, comb(m, 2)))
    verify = rng.normal(size=calibrate.shape)

    def top(z):
        a = np.zeros((len(z), m, m))
        a[:, j, k] = a[:, k, j] = z
        return np.linalg.eigvalsh(a)[:, -1]

    eig_cut = np.quantile(top(calibrate), .95)
    print("Gaussian limit, m=4, delta=1.5. Eigenvalue null rate",
          np.mean(top(verify) > eig_cut))
    for s in (2, 3, 4):
        templates = np.array(list(orbit(m, s)), dtype=float)
        def ll(w):
            return log_lr(w, templates, delta)
        cut = np.quantile(ll(calibrate), .95)
        other = verify+delta*templates[0]
        # Bounded form of the NP dual under the null, using E_0 LR = 1.
        alt = ll(other) > cut
        eig = top(other) > eig_cut
        null = ll(verify)
        dual = 1+.05*exp(cut)-np.exp(np.minimum(null, cut)).mean()
        print("s, LR null, LR power, eigenvalue power, paired gap SE, LR dual",
              s, np.mean(null > cut), alt.mean(), eig.mean(),
              np.std(alt.astype(float)-eig)/sqrt(trials), dual)


def projected():
    # Use the full fit, including the dense inverse. Test on independent data,
    # with a factor concentrated in the first residual basis coordinate.
    rng = np.random.default_rng(2028)
    n, r, m = 144, 96, 4
    u = np.linalg.qr(rng.normal(size=(n, r)))[0]
    fit = FactorTest(u)
    scale = np.sqrt(.5+(np.indices((n, m)).sum(axis=0) % 2))
    for mode in ("null", "factor"):
        counts = [0, 0]
        for _ in range(2000):
            x = scale*(3*(rng.random(size=(n, m)) < 1/3)-1)/sqrt(2)
            y = u @ (u.T @ x)
            if mode == "factor":
                y += sqrt(1.5)*r**.25*u[:, :1]*np.array([1., -1., 1., 0.])
            for i, method in enumerate(("gaussian", "signs")):
                p = fit.pvalue(y, s=3, c=1.5, rng=rng, draws=39, reference=method)
                counts[i] += int(p <= .05)
        print("Projected skew noise,", mode, "Gaussian and sign rejections:", counts)


def likelihood_check():
    # Independent finite Gaussian likelihood via a Wishart sample Gram matrix.
    # Use delta itself at each rank to isolate the Taylor expansion error.
    rng = np.random.default_rng(2027)
    m, s, delta, reps = 4, 3, 1.5, 12000
    j, k = np.triu_indices(m, 1)
    templates = np.array(list(orbit(m, s)), dtype=float)
    h = np.zeros((len(templates), m, m))
    h[:, j, k] = h[:, k, j] = templates
    errors = []
    for r in (256, 4096, 65536):
        # Bartlett decomposition of Wishart(I_m, r).
        lower = np.tril(rng.normal(size=(reps, m, m)), -1)
        i = np.arange(m)
        lower[:, i, i] = np.sqrt(rng.chisquare(r-i, size=(reps, m)))
        gram = lower @ lower.transpose(0, 2, 1)
        cov = np.eye(m) + delta*h/sqrt(r)
        inner = np.einsum("bij,tij->bt", gram, np.linalg.inv(cov)-np.eye(m))
        finite = -.5*(inner+r*np.linalg.slogdet(cov)[1])
        exact = np.logaddexp.reduce(finite, axis=1)-log(len(templates))
        approx = log_lr(gram[:, j, k]/sqrt(r), templates, delta)
        errors.append(float(np.sqrt(np.mean((exact-approx)**2))))
    print("Finite vs limiting log LR, RMS at ranks 256, 4096, 65536:", errors)
    assert errors[0] > errors[1] > errors[2] and errors[2] < .1


if __name__ == "__main__":
    implementation()
    pair()
    envelope()
    likelihood_check()
    projected()
