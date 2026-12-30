"""Cross-checks for design.md and frames.md. Run with NumPy and SciPy."""
from math import pi, sqrt

import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm

from design import UniformFactorTest, fit_direction
from factor import capped_square


def check_projection(rng):
    # Independent optimization in coefficient space with the Frobenius constraint.
    worst = 0.
    cases = 0
    for r in (3, 5, 9):
        for u in (np.eye(r), np.vstack((np.eye(r), -np.eye(r)))/sqrt(2),
                  np.linalg.qr(rng.normal(size=(2*r+1, r)))[0]):
            gram = (u @ u.T)**2
            n = len(u)
            for x in (rng.normal(size=r), 4*rng.normal(size=r), np.ones(r)):
                fit = fit_direction(u, x)
                y = (u @ x)**2/r
                result = minimize(lambda c: -c @ y, np.zeros(n), jac=lambda c: -y,
                                  bounds=[(-1., 1.)]*n, method="SLSQP",
                                  constraints=dict(type="ineq",
                                                   fun=lambda c: 1-c @ gram @ c,
                                                   jac=lambda c: -2*gram @ c),
                                  options=dict(ftol=1.e-11, maxiter=2000))
                c = np.clip(result.x, -1., 1.)
                c /= max(1., sqrt(c @ gram @ c))
                lower = c @ y
                # A feasible matrix lower bounds q. Every multiple gives a dual
                # upper bound via Cauchy-Schwarz and the box support function.
                v = gram @ c
                ratios = np.divide(y, v, out=np.zeros(n), where=v != 0)
                upper = min(abs(t)*sqrt(c @ v)+np.sum(abs(y-t*v)) for t in (0., *ratios))
                assert lower <= upper+1e-8 and upper-lower < 2e-4, (lower, upper)
                assert fit.lower <= upper+1e-8 and lower <= fit.upper+1e-8
                if len(u) == r:
                    exact = np.linalg.norm(x**2)/r
                    assert lower-1e-8 <= exact <= upper+1e-8
                worst = max(worst, upper-lower)
                cases += 1
    print("Independent constrained fits", cases, "largest numerical dual gap", worst)


def haar(rng):
    z0 = norm.ppf(.75)
    c = 4*z0*norm.pdf(z0)
    print("rank  n/r^2  raw_F^2  prediction  feasible  asymptotic witness")
    for r in (16, 48, 96):
        for ratio in (.5, 2., 5.):
            n = round(ratio*r*r)
            data = []
            for _ in range(24):
                z = rng.normal(size=(n, r))
                signs = np.sign(z[:, 0]**2-z0**2)
                b = z.T @ (signs[:, None]*z)/n
                vals, vecs = np.linalg.eigh(z.T @ z/n)
                invroot = (vecs/np.sqrt(vals)) @ vecs.T
                a = invroot @ b @ invroot
                data.append((np.sum(b*b), a[0, 0]/max(1., np.linalg.norm(a))))
            pred = c*c+1/ratio
            f, witness = np.mean(data, axis=0)
            print(r, ratio, *(round(x, 5) for x in (f, pred, witness, c/max(1., sqrt(pred)))))


def narrow(rng):
    # d I - eps (ss' - I)/r from the deterministic pair frame.
    a, b, eps = 1/3, 1., .2
    d = b-eps
    cutoff = norm.ppf(.975)
    limit = 1-(b-a)*eps*2/(pi*b*d)
    print("Pair-frame limit variance, two-sided rejection", limit, 2*norm.sf(cutoff/sqrt(limit)))
    for r in (32, 256, 1024):
        stats = []
        for _ in range(100):
            g, noise, z = rng.normal(size=(3, 400, r))
            x = sqrt(b-a)*g+sqrt(a)*noise
            s = np.sign(g)/sqrt(r)
            proj = s*np.sum(s*z, axis=1, keepdims=True)
            y = sqrt(d+eps/r)*(z-proj)+sqrt(d+eps/r-eps)*proj
            y += g/(r*np.linalg.norm(g, axis=1, keepdims=True))
            stats.append(np.sum(x*y, axis=1)/sqrt(r*b*d))
        values = np.concatenate(stats)
        print("rank, draws, variance, rejection", r, len(values), values.var(),
              np.mean(abs(values) > cutoff))


def identity_size(rng):
    # For U=I and r>=64, D=sqrt(3/r) and L=3 at these ranks.
    # On a pass both conditional fits are mean(x^2 y^2) and the cap can
    # only decrease that fit. Compare the union with the cap alone.
    z = norm.ppf(.975)
    for r in (64, 1024):
        eta = (3/r)**(1/12)
        for label in ("Gaussian", "centered exponential"):
            totals = np.zeros(3, dtype=int)
            for _ in range(100):
                shape = (200, 2, r)
                y = rng.normal(size=shape) if label == "Gaussian" else rng.exponential(size=shape)-1
                squares = y*y/r
                guard = np.any((np.sum(squares, axis=2) > 2.5) |
                               (np.sum(squares**2, axis=2) > eta), axis=1)
                cap = capped_square(y, 3.)
                variance = np.clip(np.mean(cap[:, 0]*cap[:, 1], axis=1), .25, 2.25)
                reject = abs(np.sum(y[:, 0]*y[:, 1], axis=1)) > z*np.sqrt(r*variance)
                totals += np.sum([guard, reject, guard | reject], axis=1)
            print("Identity null, guard, cap, union per 20000", r, label, totals)


def check_rule(rng):
    r = 64
    for u in (np.eye(r), np.linalg.qr(rng.normal(size=(2*r, r)))[0]):
        test = UniformFactorTest(u, rng=rng)
        y = u @ rng.normal(size=(r, 3))
        rows = test.comparisons(y)
        assert rows.shape == (4, 3)
        assert np.allclose(rows[0], test.base.edges(y)[0])
        for j in range(3):
            assert np.isclose(rows[j+1, 2-j], rows[0, 2-j])
            # Directly rebuild both incident edge denominators from the other column.
            f = fit_direction(u, u.T @ y[:, j])
            for edge, (left, right) in enumerate(((0, 1), (0, 2), (1, 2))):
                if j in (left, right):
                    other = u.T @ y[:, left+right-j]
                    fitted = np.clip(other @ f.matrix @ other, .25, 2.25)
                    assert np.isclose(rows[j+1, edge], y[:, left] @ y[:, right]/sqrt(r*fitted))
        mix = [(.5, 2, 2.8), (.5, 3, 2.7)]
        p = test.pvalue(y, mixture=mix, rng=rng)
        assert 0 < p <= 1
        assert test.pvalue(100*y, mixture=mix, rng=rng) == 0
        print("Uniform comparison", len(u), r, "p =", p)
    test = UniformFactorTest(np.eye(r), rng=rng)
    y = rng.normal(size=(r, 2))
    y[0, 0] = sqrt(1.3*r)
    assert np.sum(y[:, 0]**2) < 2.5*r
    assert test.comparisons(y) is None


if __name__ == "__main__":
    check_projection(np.random.default_rng(411))
    check_rule(np.random.default_rng(412))
    identity_size(np.random.default_rng(415))
    haar(np.random.default_rng(413))
    narrow(np.random.default_rng(414))
