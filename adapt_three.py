"""Numerical power shortfall for three columns. See adaptation.md.

The strength parameter t here is the Euclidean length of the Gaussian shift,
delta * sqrt(comb(s, 2)). The mixture combines likelihoods before thresholding.
Requires NumPy and SciPy. Quadrature errors are not interval-certified.
"""
from functools import lru_cache
from math import comb, pi, sqrt

import numpy as np
from scipy.optimize import minimize
from scipy.special import ndtr
from scipy.stats import chi

from factor_orbit import orbit


class Sphere:
    def __init__(self, order=16, alpha=.05):
        nodes, weights = np.polynomial.legendre.leggauss(order)
        nodes = (nodes+1)/2
        u, y = np.meshgrid(nodes, nodes)
        u, v = u.ravel(), (u*y).ravel()
        direction = np.stack((np.ones_like(u), u, v), axis=1)
        norm = np.linalg.norm(direction, axis=1)
        angle = direction/norm[:, None]
        angle = np.vstack((angle, angle*[1, 1, -1]))
        quad = 6/pi*np.outer(weights/2, weights/2).ravel()*u/norm**3
        self.weight = np.tile(quad, 2)
        assert abs(self.weight.sum()-1) < 1e-8
        self.weight /= self.weight.sum()
        self.angle = angle
        self.dot = {s: angle @ np.array(list(orbit(3, s))).T/sqrt(comb(s, 2))
                    for s in (2, 3)}
        self.alpha = alpha
        self.radius = chi.isf(alpha, 3)

    def boundary(self, mix):
        """Solve for all radial cutoffs and one common log threshold by Newton."""
        components = [(p, s, t) for p, s, t in mix if p > 0]
        if not components or min(t for p, s, t in components) <= 0:
            raise ValueError("need a positive weight and strictly positive strengths")
        slope = np.concatenate([t*self.dot[s] for p, s, t in components], axis=1)
        offset = np.concatenate([np.full(self.dot[s].shape[1],
                                         np.log(p/self.dot[s].shape[1])-t*t/2)
                                 for p, s, t in components])
        r = np.full(len(self.weight), self.radius)
        for _ in range(40):
            exponents = r[:, None]*slope+offset
            top = exponents.max(axis=1)
            raw = np.exp(exponents-top[:, None])
            total = raw.sum(axis=1)
            score = top+np.log(total)
            derivative = np.sum(raw*slope, axis=1)/total
            pdf = sqrt(2/pi)*np.exp(-.5*r*r)
            tail = 2*ndtr(-r)+r*pdf
            error = self.weight @ tail-self.alpha
            ratio = self.weight*r*r*pdf/derivative
            log_cut = (ratio @ score+error)/ratio.sum()
            if np.max(np.abs(log_cut-score)) < 2e-12 and abs(error) < 1e-13:
                return r, log_cut
            change = (log_cut-score)/derivative
            r += change/max(1., np.max(-2*change/r))
        raise ArithmeticError("radial solve failed to converge")

    def power(self, r, s, t):
        """Gaussian radial tail integrated from cutoff r to infinity."""
        z = t*self.dot[s]
        lower = r[:, None]-z
        inner = ((lower+2*z)*np.exp(-.5*lower**2)*sqrt(2/pi)
                 + 2*(1+z*z)*ndtr(-lower))
        return self.weight @ np.mean(inner*np.exp(.5*(z*z-t*t)), axis=1)

    @lru_cache(maxsize=16384)
    def envelope(self, s, t):
        if t == 0:
            return self.alpha
        return self.power(self.boundary([(1., s, t)])[0], s, t)

    def regret(self, r, s, t):
        return self.envelope(s, t)-self.power(r, s, t)

    def dual(self, mix):
        r, _ = self.boundary(mix)
        return sum(p*self.regret(r, s, t) for p, s, t in mix if p > 0)


def two_points(values):
    p, t, u = values
    return [(p, 2, t), (1-p, 3, u)]


def candidate(sphere):
    opt = minimize(lambda x: -sphere.dual(two_points(x)), [.5, 3., 3.],
                   method="L-BFGS-B", bounds=[(.01, .99), (.25, 7.), (.25, 7.)],
                   options={"ftol": 1e-14, "gtol": 1e-9, "eps": 1e-6})
    if not opt.success:
        raise ArithmeticError(opt.message)
    return two_points(opt.x)


def search_grid(sphere, radii, tol=2e-7):
    """Bound regret between grid points by the curvature argument in the note.

    Covers t in [0,12] plus the common Gaussian tail bound. These are
    numerical bounds assuming exact integration and radial solves.
    """
    import heapq
    from scipy.stats import norm

    points = {}
    queue = []
    best = -np.inf
    arg = None

    def insert(s, left, right):
        nonlocal best, arg
        for t in (left, right):
            if (s, t) not in points:
                loss = sphere.regret(radii, s, t)
                points[s, t] = loss
                if loss > best:
                    best, arg = loss, (s, t)
        bound = max(points[s, left], points[s, right])+norm.pdf(1)*(right-left)**2/2
        heapq.heappush(queue, (-bound, s, left, right))

    for s in (2, 3):
        for i in range(24):
            insert(s, i/2, (i+1)/2)
    while -queue[0][0] > best+tol:
        _, s, left, right = heapq.heappop(queue)
        mid = (left+right)/2
        insert(s, left, mid)
        insert(s, mid, right)
    return best, max(-queue[0][0], ndtr(3*sphere.radius-12)), arg, len(points)


def spectral(sphere):
    from scipy.optimize import brentq

    matrix = np.zeros((len(sphere.weight), 3, 3))
    j, k = np.triu_indices(3, 1)
    matrix[:, j, k] = matrix[:, k, j] = sphere.angle
    largest = np.linalg.eigvalsh(matrix)[:, -1]
    cut = brentq(lambda z: sphere.weight @ chi.sf(z/largest, 3)-sphere.alpha, 0, 10)
    return cut/largest


def check_direct(sphere, mixture):
    # Independent simulation using raw template scores in Cartesian coordinates.
    from factor import mixture_score
    rng = np.random.default_rng(20261230)
    z = rng.normal(size=(300000, 3))
    score = mixture_score(3, mixture)
    r, cut = sphere.boundary(mixture)
    assert np.max(np.abs(score(sphere.angle*r[:, None])-cut)) < 1e-10
    size = np.mean(score(z) > cut)
    print("Cartesian null rate", size)
    assert abs(size-sphere.alpha) < .003
    for _, s, t in mixture:
        shift = t*np.array(next(orbit(3, s)))/sqrt(comb(s, 2))
        emp = np.mean(score(z+shift) > cut)
        target = sphere.power(r, s, t)
        print("subset, simulated power, quadrature", s, emp, target)
        assert abs(emp-target) < .005


def check_fit(mixture):
    """Verify coefficient units, a singular frame and the shifted mean formula."""
    from factor import FactorTest, log_lr, mixture_score
    rng = np.random.default_rng(2027)
    for basis in (np.linalg.qr(rng.normal(size=(24, 5)))[0],
                  np.repeat(np.eye(5), 2, axis=0)/sqrt(2)):
        r = basis.shape[1]
        p = basis @ basis.T
        h = p.diagonal()
        root = np.sqrt(h)
        b = p**2 / np.outer(root, root)
        inv = np.linalg.pinv(b, rcond=1e-10, hermitian=True)
        u = basis[:, 0]
        variances = rng.uniform(.5, 1.5, (len(h), 2))
        mu = u[:, None]*[2., -1.]
        signal = mu**2/root[:, None]
        assert np.allclose(b @ inv @ signal, signal)
        mean = ((p**2) @ variances + mu**2)/root[:, None]
        fitted = mean[:, 0] @ inv @ mean[:, 1]
        cov = [(p*v) @ p for v in variances.T]
        true = (np.trace(cov[0] @ cov[1]) + mu[:, 0] @ cov[1] @ mu[:, 0]
                + mu[:, 1] @ cov[0] @ mu[:, 1])
        extra = signal[:, 0] @ inv @ signal[:, 1]
        assert extra >= 0 and np.isclose(fitted, true+extra)
        test = FactorTest(basis, loading_floor=1.)
        y = basis @ rng.normal(size=(r, 3))
        z, _ = test.edges(y)
        direct = sum(weight*np.exp(log_lr(z, list(orbit(3, s)), t/sqrt(comb(s, 2))))
                     for weight, s, t in mixture)
        assert np.isclose(np.exp(mixture_score(3, mixture)(z)), direct)
        for ref in ("signs", "gaussian"):
            val = test.mixture_pvalue(y, mixture=mixture, rng=rng, draws=255, reference=ref)
            assert 0 < val <= 1
    print("Shifted pseudoinverse identities and both mixture references checked")


if __name__ == "__main__":
    np.set_printoptions(precision=9)
    fit = candidate(Sphere(16))
    print("Two-point candidate (weight, s, t)\n", np.array(fit))
    for order in (12, 24):
        sphere = Sphere(order)
        radii, cut = sphere.boundary(fit)
        dual = sphere.dual(fit)
        print("Order, log cutoff, dual", order, cut, dual)
        for label, region in (("mixture", radii), ("eigenvalue", spectral(sphere)),
                              ("sum of squares", np.full_like(radii, sphere.radius))):
            low, high, arg, n = search_grid(sphere, region)
            print(f"{label}: {low:.9f} to {high:.9f}, near {arg}, {n} evaluations")
            if label == "mixture":
                assert dual-1e-8 < high < dual+1e-6
    check_direct(sphere, fit)
    check_fit(fit)
