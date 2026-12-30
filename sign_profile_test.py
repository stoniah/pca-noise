"""Independent smoothed sign-CDF projections. Requires NumPy and SciPy."""
from functools import lru_cache

import numpy as np
from scipy.special import airy, ndtr, roots_hermitenorm, roots_legendre

from edge_signs import edge


@lru_cache(None)
def rule(nodes):
    t, w = roots_legendre(nodes)
    end = 16+nodes/10
    return (t+1)*(end/2), np.sqrt(w*(end/2))


def f1(s, nodes):
    # Derivative of det(I-H_s), using cofactors in an orthonormal eigenbasis.
    t, w = rule(nodes)
    h, dh = airy(s+t[:, None]+t[None, :])[:2]
    base = np.outer(w, w)
    eig, vec = np.linalg.eigh(np.eye(nodes)-h*base)
    deriv = np.sum(vec*((-dh*base)@vec), axis=0)
    return sum(d*np.prod(np.delete(eig, j)) for j, d in enumerate(deriv))


def smoothed(s, bandwidth, points, nodes):
    x, w = roots_hermitenorm(points)
    return np.dot(w, [f1(s+bandwidth*y, nodes) for y in x])/np.sqrt(2*np.pi)


def limiting(s, bandwidth):
    low = smoothed(s, bandwidth, 24, 56)
    high = smoothed(s, bandwidth, 40, 84)
    assert abs(low-high) < 1e-9, (s, low, high)
    return high


def samples(n, p, count, rng):
    b, h = edge(n, p)
    g = p/n
    batch = min(256, 200000//(n*p))
    for k in range(0, count, batch):
        x = rng.standard_normal((min(count-k, batch), n, p))
        x /= np.linalg.norm(x, axis=1, keepdims=True)
        c = x.swapaxes(-1, -2) @ x
        y, v = np.linalg.eigh(c)
        top = y[:, -1]
        z2 = v[:, :, -1]**2*top[:, None]
        r = (c*c).sum(axis=-1)
        s = ((c@c)*c).sum(axis=-1)
        weight = top**2-(r*z2).sum(axis=-1)
        grad3 = (12*(top**3-(s*z2).sum(axis=-1))-24*(1+g-2/n)*weight)
        # Construct the signed scores without using the eigenvalue derivatives.
        pair = r.sum(axis=-1)-p*(1+(p-1)/n)
        off = c.copy()
        idx = np.arange(p)
        off[:, idx, idx] = 0.
        tri = (off*(off@off)).sum(axis=(-2, -1))-3*(p-2)/n*pair-p*(p-1)*(p-2)/n**2
        yield np.stack(((top-b)/h, n*h/(4*b*np.sqrt(g))*pair, n*h/(6*b*g)*tri,
                        weight/(2*b*np.sqrt(g)), grad3/(36*b*g)), axis=1)


def close_pairs():
    # Plant progressively closer top pairs. This deliberately changes the law.
    rng = np.random.default_rng(41127)
    for n, p in ((32, 16), (48, 48), (32, 64)):
        _, h = edge(n, p)
        # Generate the eigenvalues only. A fresh independent QR rotation makes
        # the full right basis unambiguous in rectangular cases.
        vals = np.linalg.svd(rng.normal(size=(64, n, p)), compute_uv=False)**2/n
        vals = np.pad(vals, ((0, 0), (0, p-vals.shape[1])))
        v = np.linalg.qr(rng.normal(size=(64, p, p)))[0]
        for scale in (1., .01, 1e-6):
            y = vals.copy()
            y[:, 1] = y[:, 0]-scale*(y[:, 0]-y[:, 1])
            w = (v*y[:, None, :])@v.swapaxes(-1, -2)
            d = w.diagonal(axis1=1, axis2=2)
            z = 1/np.sqrt(d)
            lam = np.linalg.eigvalsh(z[:, :, None]*w*z[:, None, :])[:, -1]
            e = v.swapaxes(-1, -2)@((d-1)[:, :, None]*v)
            errors = []
            costs = []
            for yi, li, ei in zip(y, lam, e):
                # Retain two roots. Test the exact Schur complement at the true
                # root against reconstructing the normalized covariance matrix.
                sub = np.diag(li-yi[2:])+li*ei[2:, 2:]
                assert np.linalg.eigvalsh(sub)[0] > 0
                update = -li*ei[:2, :2]+li**2*ei[:2, 2:]@np.linalg.solve(sub, ei[2:, :2])
                eff = np.diag(yi[:2])+update
                assert abs(np.linalg.eigvalsh(eff)[-1]-li) < 1e-10
                gap = yi[0]-yi[1]
                bound = np.linalg.norm(update, 2)**2/gap
                assert -1e-10 <= li-eff[0, 0] <= bound+1e-10
                # Both approximations use the true top root in the far inverse.
                single = eff[0, 0]+eff[0, 1]**2/gap
                errors.append((abs(li-eff[0, 0])/h, abs(li-single)/h))
                costs.append((li-eff[0, 0])/bound)
            a, c = np.median(errors, axis=0)
            print("planted", n, p, scale, f"median errors {a:.4g} {c:.4g}",
                  f"max bound fraction {max(costs):.4g}")


def run():
    close_pairs()
    rng = np.random.default_rng(20261230)
    bandwidth = .5
    for n, p, count in [(16, 8, 131072), (32, 16, 65536), (64, 32, 32768),
                        (128, 64, 8192), (64, 64, 8192), (32, 64, 8192)]:
        b, h = edge(n, p)
        a = b/(n*h*np.sqrt(p/n))
        y, p2, p3, m2, m3 = np.concatenate(list(samples(n, p, count, rng))).T
        for s in (-1.25, 0.):
            t = (s-y)/bandwidth
            k = np.exp(-.5*t*t)/(np.sqrt(2*np.pi)*bandwidth)
            baseline = limiting(s, bandwidth)
            shifted = limiting(s+2.5*a, bandwidth)
            print(n, p, count, s, "TW", f"{baseline:.6f}", "shift", f"{shifted:.6f}", end="")
            for score, grad in ((p2, m2), (p3, m3)):
                # Estimate minus the normalized CDF coefficient. Subtract a
                # deterministic constant inside the score pairing to cut noise.
                estimate = grad*k
                residual = -score*(ndtr(t)-.5)-estimate
                print(f" | {estimate.mean():.6f} ({estimate.std(ddof=1)/np.sqrt(count):.6f})"
                      f" diff {residual.mean():.6f} ({residual.std(ddof=1)/np.sqrt(count):.6f})",
                      end="")
            print(flush=True)


if __name__ == "__main__":
    run()
