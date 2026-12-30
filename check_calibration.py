"""Finite certificate and independent checks for fixed-calibration.md."""
from fractions import Fraction as Q
from itertools import product
from math import prod

from check_fixed import combine, inner, orbits


def certificate():
    # After clearing (N+4)(N+8), each polynomial has bidegree at most (5,5).
    for n, p in product(range(3, 10), repeat=2):
        N = n*p
        D = (N+4)*(N+8)
        mu = Q(n+p+1, N+2)
        tau2 = Q(4*(n-1)*(p-1)*(n+2)*(p+2), (N+2)**2*(N+4)*(N+6))
        a = Q(3*(n+p+2), N+8)
        b = (4*a*(n+p+1)-6)/(6*(N+4))
        g = combine((1, (3,)), (-a, (2, 1)), (b, (1, 1, 1)))
        assert a*mu-b-mu**2-tau2 == (N+2)*tau2/4
        full = 6*N*prod((d-2)*(d-1)*(d+2)*(d+4) for d in (n, p))
        signed = (24*N*(n-2)*(n-1)*(p-2)*(p-1)
                  * (2*n*n+3*n*p+6*n+2*p*p+6*p-4))
        for keep, target in [(False, full), (True, signed)]:
            assert D*inner(n, p, g, orbits((3,)), keep) == target
            assert D*inner(n, p, g, g, keep) == target


def enumerate_covariance():
    # A finite law with unequal masses, E Q=0 and E Q^2=1.
    law = [(0, -2, Q(1, 6)), (1, 1, Q(1, 3)), (4, 0, Q(1, 2))]
    H = G = L = 0
    for (x, s, p), (y, t, q) in product(law, repeat=2):
        z = p*q*abs(x-y)
        H += z/2
        G -= s*t*z/2
        L += s*s*z
    L -= H
    for m in (2, 3, 4, 5):
        err = avg2 = weighted = 0
        for obs in product(law, repeat=m):
            y, s, p = zip(*obs)
            for x, width in [(0, 1), (1, 3)]:
                f = sum(pr for yi, _, pr in law if yi <= x)
                a = sum(si*pr for yi, si, pr in law if yi <= x)
                fm = Q(sum(yi <= x for yi in y), m)
                am = sum(si*((yi <= x)-fm) for yi, si in zip(y, s))/(m-1)
                mass = prod(p)*width
                err += mass*(am-a)**2
                avg2 += mass*(fm-f)**2
                weighted += mass*a*am
        assert err == (L-Q(m-2, m-1)*G+H/(m-1))/m
        assert avg2 == H/m and weighted == G


def numerical():
    import numpy as np
    from fixed_reference import Scores, draw_spectra, fit
    from simulate_fixed_reference import distances

    rng = np.random.default_rng(216)
    for n, p in [(3, 3), (3, 4)]:
        model = Scores(n, p)
        x = rng.standard_normal((n, p))
        signs = np.array(list(product((-1, 1), repeat=n*p))).reshape(-1, n, p)
        ev = np.linalg.svd(signs*x, compute_uv=False)**2/np.sum(x*x)
        q = model.normalized((ev**2).sum(1), (ev**3).sum(1))
        np.testing.assert_allclose(q.mean(0), model.signed(x), atol=2e-12)
        np.testing.assert_allclose(Scores(p, n).signed(x.T), model.signed(x),
                                   atol=2e-12)
        ref = fit(n, p, 73, np.random.default_rng(5))
        y, q = draw_spectra(model, 73, np.random.default_rng(5))
        for t, coef in zip(ref.knots, ref.coefficients):
            native = np.cov(np.column_stack((q, y <= t)).T)[:2, 2]
            np.testing.assert_allclose(coef, native, atol=1e-14)
        H, L, G = distances(y, q)
        dist = np.abs(y[:, None]-y)/len(y)/(len(y)-1)
        np.testing.assert_allclose(H, dist.sum()/2)
        np.testing.assert_allclose(L, dist.sum(1) @ (q*q)-H)
        np.testing.assert_allclose(G, -np.diag(q.T @ dist @ q)/2)
        assert 0 < model.conservative_weight(73) < 1
        for w in (0, None, 1):
            for obs in (x, np.eye(n, p), np.ones((n, p))):
                fitted = ref.cdf(obs, w)
                z = model.signed(obs)
                raw = ref.baseline + ref.coefficients @ z * (
                    w if w is not None else model.conservative_weight(73))
                gaps = np.diff(ref.knots)
                assert np.all(np.diff(np.r_[0, fitted]) >= 0)
                assert fitted[-1] == 1
                # Projection variational inequality on all monotone box vertices.
                for k in range(len(fitted)):
                    direction = (np.arange(len(fitted)) >= k)-fitted
                    assert gaps @ ((raw-fitted)*direction)[:-1] < 1e-10
        limits = ref.evaluate(x, [-np.inf, *ref.knots, np.inf], 0)
        np.testing.assert_allclose(limits, np.r_[0, ref.baseline, 1])
    # Reconstruct the bidiagonal matrix independently, including the other solver.
    for n, p in ((4, 7), (51, 49)):
        model = Scores(n, p)
        y, q = draw_spectra(model, 5, np.random.default_rng(34))
        gen = np.random.default_rng(34)
        m = min(n, p)
        diag = np.sqrt(gen.chisquare(max(n, p)-np.arange(m), size=(5, m)))
        sub = np.sqrt(gen.chisquare(m-1-np.arange(m-1), size=(5, m-1)))
        for i in range(5):
            mat = np.diag(diag[i])+np.diag(sub[i], -1)
            ev = np.linalg.svd(mat, compute_uv=False)**2
            ev /= ev.sum()
            ratio = p/n
            b = (1+np.sqrt(ratio))**2
            h = b**(2/3)*ratio**(-1/6)*n**(-2/3)
            np.testing.assert_allclose(y[i], (p*ev[0]-b)/h, atol=1e-11)
            np.testing.assert_allclose(q[i], model.normalized(
                sum(ev**2), sum(ev**3)), atol=1e-10)
    print("Fixed calibration: sign enumeration, CDF projection, pair sums and SVD")


if __name__ == "__main__":
    certificate()
    enumerate_covariance()
    print("Fixed calibration: exact Fischer interpolation and covariance variance")
