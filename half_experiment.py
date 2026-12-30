"""Independent finite diagnostics for half_leverage.py. NumPy only."""
from itertools import permutations, product

import numpy as np
from numpy.polynomial.hermite_e import hermegauss

from half_leverage import fit, pvalue, score


def stacked(o):
    return np.vstack([np.eye(len(o)), o])/np.sqrt(2)


def verify_weights(u, b, info):
    n = len(u)
    assert np.min(np.linalg.eigvalsh(b)) > -1e-10
    assert np.max(np.trace(b, axis1=1, axis2=2)) < 1+1e-10
    assert np.max(np.linalg.eigvalsh(b.sum(axis=0))) < n**.4+1e-10
    # Retain all n directions to check the post-clipping additive claim.
    a = (u @ u.T)**2
    d = np.diag(np.maximum(1-2*(u*u).sum(axis=1), 0.))
    t = info["t"]
    target = (2*t*(1-t)*a-t*t*d)/np.log2(2*n)-info["tolerance"]*(a+t*d)
    rng = np.random.default_rng(413)
    for v in rng.uniform(-1, 1, (20, n)):
        s = u.T @ (v[:, None]*u)
        z = np.einsum("ni,nij,nj", u @ s, b, u @ s)
        assert z+info["clipped"]+1e-8 >= (
            v @ (target @ v)-info["violation"]*(v @ v))/2


def direct_wick(u, b):
    # Rebuild the symmetric four-tensor, then integrate mean and variance.
    n, r = u.shape
    assert r == 3
    t = np.zeros((r,)*4)
    for a, block in zip(u, b):
        val, vec = np.linalg.eigh(block)
        for c, w in zip(val, vec.T):
            aa, ww = np.outer(a, a), np.outer(w, w)
            t += c*(n**.1*np.multiply.outer(aa, aa)
                    + np.multiply.outer(ww, ww)/n**.1 + np.multiply.outer(aa, ww))
    t = sum(t.transpose(p) for p in permutations(range(4)))/24
    points, weights = hermegauss(5)
    z = np.array(list(product(points, repeat=r)))
    wt = np.prod(list(product(weights, repeat=r)), axis=1)/(2*np.pi)**(r/2)
    root = np.array([[1., 0, 0], [.45, 1.3, 0], [-.3, .11, .8]])
    cov = root @ root.T
    x = z @ root.T
    lam = np.trace(cov)/r
    s = cov-lam*np.eye(r)
    tr = np.einsum("iikl->kl", t)
    ts = np.einsum("ijkl,ij->kl", t, s)
    mean = 3*np.sum(ts*s)
    transformed = np.einsum("ijkl,ia,jb,kc,ld->abcd", t, root, root, root, root)
    var = 24*(transformed**2).sum()+72*((root.T @ ts @ root)**2).sum()

    def wick(scale):
        return (np.einsum("ijkl,ni,nj,nk,nl->n", t, x, x, x, x)
                - 6*scale*np.einsum("ij,ni,nj->n", tr, x, x)
                + 3*scale**2*np.trace(tr))

    q = wick(lam)
    scales = (x*x).mean(axis=1)
    pick = scales > 1e-10
    raw = score(x[pick], u, b)
    bias = (-12*np.sum(tr*(cov @ cov))/r
            + 6*np.trace(tr)*np.trace(cov @ cov)/r**2)
    err = max(abs(q @ wt-mean), abs(((q-mean)**2 @ wt)/var-1),
              abs(wick(scales) @ wt-mean-bias),
              np.max(abs(raw-wick(scales)[pick]/scales[pick]**2)),
              np.max(abs(raw-score(-17*x[pick], u, b))))
    assert err < 1e-9
    return err


def report(label, u, **kw):
    b, info = fit(u, **kw)
    verify_weights(u, b, info)
    print(label, len(u), info["rank"], info["clipped"],
          *(f"{info[k]:.6g}" for k in ("residual", "violation", "max_load")))
    return b


def diagnostics():
    rng = np.random.default_rng(91822)
    for r in (8, 16, 32, 64):
        u = stacked(np.eye(r)-2/r)
        if r == 64:
            report("one step", u, steps=1)
        b = report("reflection", u)
        v = np.tile([1., -1.], r//2)
        s = u.T @ (np.r_[v, -v][:, None]*u)
        print("  retained fraction", np.einsum("ni,nij,nj", u @ s, b, u @ s)/(s*s).sum())
    for n, r in [(8, 8), (16, 8), (32, 8), (128, 4)]:
        u = np.linalg.qr(rng.normal(size=(n, r)))[0]
        report("dense", u)
    u = stacked(np.linalg.qr(rng.normal(size=(12, 12)))[0])
    b = report("two bases", u)
    x = np.random.default_rng(42).normal(size=(3, 12))
    exact = pvalue(x, u, b, rng=np.random.default_rng(541), draws=79)
    ref = score(np.random.default_rng(541).normal(size=(79, 12)), u, b)
    for i, row in enumerate(x):
        assert exact[i] == (1+np.sum(ref >= score(row, u, b)))/80
    assert pvalue(x[0], u, 0*b, rng=np.random.default_rng(3), draws=17) == 1
    for angle in (.1, 1e-4, 1e-7):
        o = np.eye(8)
        o[:2, :2] = [[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]]
        report(str(angle), stacked(o))
    u = stacked(np.linalg.qr(rng.normal(size=(3, 3)))[0])
    b = report("quadrature", u)
    print("Maximum Wick discrepancy", direct_wick(u, b))


def finite_power():
    # A single common null reference. These proportions have simulation error.
    rng = np.random.default_rng(907)
    r = 24
    u = stacked(np.linalg.qr(rng.standard_normal((r, r)))[0])
    weights, info = fit(u)
    verify_weights(u, weights, info)
    signs = np.tile([1., -1.], r//2)

    def simulate(root, size):
        out = []
        for start in range(0, size, 128):
            z = rng.normal(size=(min(128, size-start), r))
            out.append(score(z @ root.T, u, weights))
        return np.concatenate(out)

    refs = np.sort(simulate(np.eye(r), 16383))
    for label, change in [("null", 0.), ("moderate", .4), ("strong", .9)]:
        v = 1+change*np.r_[signs, -signs]
        cov = u.T @ (v[:, None]*u)
        root = np.linalg.cholesky(cov)
        h = np.sum((cov-np.trace(cov)/r*np.eye(r))**2)/r
        obs = simulate(root, 8192)
        ranks = (len(refs)+1-np.searchsorted(refs, obs))/(len(refs)+1)
        print(label, "H", round(h, 6), "rejections", int(np.sum(ranks <= .05)),
              "of", len(obs), "median score", round(np.median(obs), 5))


if __name__ == "__main__":
    diagnostics()
    finite_power()
