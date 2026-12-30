"""Numerical audit of the graph boundary. Needs NumPy and SciPy."""
from fractions import Fraction as F
from itertools import product
from math import sqrt

import numpy as np
from scipy.optimize import minimize

from check_pair import connections
from polar_boundary import boundary_power, certificate, degree, score


def optimization(q, separation):
    """Minimize the three-mode objective with a free constant component."""
    n, d = q**4, degree(q)
    mult = np.array([1., n-d-1, d])
    base = 2*np.array([d, q-1, -q*q+q-1])/d**2
    # y measures q**5 times the diagonal mass split among the eigenspaces.
    # Eliminate edge intensity using total mass equality, keeping its box.
    def intensity(y):
        return d*(float(separation)-y.sum()/q**5)

    def variance(y):
        eig = intensity(y)*base+n*y/(q**5*mult)
        return q**6*(mult@(eig*eig)+2*n*(y.sum()/q**5)**2)/8

    result = minimize(variance, [0., 0., max(0., float((separation-F(1, d))*q**5))],
                      method="SLSQP", bounds=[(0., None)]*3, tol=1e-12,
                      constraints=[dict(type="ineq", fun=intensity),
                                   dict(type="ineq", fun=lambda y: 1-intensity(y))])
    assert result.success, result.message
    v = float(certificate(q, separation).variance)*q**6
    return abs(result.fun-v)


def draw(q, separation, rng):
    """Construct the regular mask and diagonal signs in a real eigenbasis."""
    n, d = q**4, degree(q)
    cert = certificate(q, separation)
    sites = np.array(list(product(range(q), repeat=4)))
    generators = [v for v in connections(q) if v < tuple((-i) % q for i in v)]
    assert 2*len(generators) == d
    mass = cert.intensity*d/2
    k = int(mass)
    amps = np.zeros(len(generators))
    amps[:k] = 1.
    if k < len(amps):
        amps[k] = sqrt(mass-k)
    rng.shuffle(amps)
    x = np.arange(n)
    adj, delta = np.zeros((2, n, n))
    for gen, amp in zip(generators, amps):
        y = ((sites+gen) % q)@np.array([q**3, q*q, q, 1])
        adj[x, y] = 1.
        delta[x, y] = amp*rng.choice([-1., 1.], n)/d
    adj = adj+adj.T
    delta = delta+delta.T
    eig, vec = np.linalg.eigh(adj)
    var = np.where(eig < 0, float(cert.negative),
                   np.where(eig > q, 0., float(cert.positive)))
    diag = vec@(np.sqrt(var)*rng.choice([-1., 1.], n))
    np.testing.assert_allclose([diag.sum(), diag@diag], [0, float(n*cert.diagonal)], atol=1e-11)
    row_abs = abs(delta).sum(1)
    np.testing.assert_allclose(row_abs, row_abs[0], atol=1e-13)
    # Compress raw profiles. The singleton gives half the diagonal.
    # Use a=1, b=5, so w=1 in this check.
    lam = 5-row_abs[0]-sqrt(n*cert.diagonal)
    singleton = 2*(lam+diag-2.5+row_abs)
    i, j = np.nonzero(np.triu(adj))
    plus = 5+4*d*np.minimum(0., delta[i, j])
    minus = 5-4*d*np.maximum(0., delta[i, j])
    raw = np.r_[singleton, plus, minus]
    assert raw.min() >= 1-1e-12 and raw.max() <= 5+1e-12
    sigma = np.diag(singleton/2)
    for sign, value in [(1, plus), (-1, minus)]:
        np.add.at(sigma, (i, i), value/(4*d))
        np.add.at(sigma, (j, j), value/(4*d))
        sigma[i, j] += sign*value/(4*d)
        sigma[j, i] += sign*value/(4*d)
    delta += np.diag(diag)
    np.testing.assert_allclose(sigma, lam*np.eye(n)+delta, atol=1e-12)
    np.testing.assert_allclose((delta**2).sum()/n, float(separation), atol=1e-13)
    b = 2*float(cert.intensity)*adj/d**2 + (vec*var)@vec.T
    kappa = b+2*np.diag(b.diagonal())
    off = delta-np.diag(diag)
    val = (diag@kappa@diag+2*np.sum(b*off**2))/8
    np.testing.assert_allclose(val, float(cert.variance), rtol=1e-11)
    np.testing.assert_allclose((b*kappa).sum()/8, val, rtol=1e-11)
    # Adversarial direction missed by the old score before adding its ridge.
    direction = np.sqrt(2.)*np.cos(2*np.pi*sites[:, 0]/q)
    np.testing.assert_allclose(adj@direction, -(q*q-q+1)*direction, atol=1e-11)
    np.testing.assert_allclose(direction@direction, n)
    np.testing.assert_allclose(kappa@direction, float(cert.minimum)*direction, atol=1e-12)
    theta = n/(n+2*d)
    old = 2*(adj+theta*(vec*np.maximum(-eig, 0.))@vec.T)/d**2
    old_k = old+2*np.diag(old.diagonal())
    np.testing.assert_allclose(old_k@direction, 0., atol=1e-12)
    return sigma/lam, b+np.eye(n)/q**6


def radial(q, z, rng):
    """Compare oracle and estimated scale on paired observations of one block."""
    n = q**4
    sep = F(1, degree(q))+F(z, q**5)
    cert = certificate(q, sep)
    sigma, weight = draw(q, sep, rng)
    diag = weight.diagonal()
    k = weight[0].sum()+2*diag[0]
    change = sigma-np.eye(n)
    u = change.diagonal()
    mu = (u@weight@u+2*np.sum(weight*change**2))/8

    def h(x):
        y = x*x-1
        return (((y@weight)*y).sum(1)-4*(y@diag)-2*diag.sum())/8

    root = np.linalg.cholesky(sigma)
    data = []
    for _ in range(128):
        x = rng.standard_normal((512, n))
        y = x@root.T
        scale = np.mean(y*y, axis=1)
        fitted = h(y/np.sqrt(scale[:, None]))
        np.testing.assert_allclose(fitted*scale**2, h(y)-k*n*(scale-1)**2/8, atol=1e-12)
        null = h(x/np.sqrt(np.mean(x*x, axis=1))[:, None])
        data.append(np.column_stack((null, h(y)-h(x)-mu, fitted-null)))
    data = np.vstack(data)
    expected, variance = map(float, cert.null_moments(1))
    sample = data[:, 0]
    for vals, reference in [(sample, expected), ((sample-expected)**2, variance), (data[:, 1], 0.)]:
        assert abs(vals.mean()-reference) < 6*vals.std(ddof=1)/sqrt(len(vals))
    print("q z, oracle mean, paired oracle error (SE), fitted gain (SE), null SD (exact, observed)",
          q, z, *(f"{v:.7f}" for v in (mu, data[:, 1].mean(), data[:, 1].std(ddof=1)/256,
                                      data[:, 2].mean(), data[:, 2].std(ddof=1)/256,
                                      sqrt(variance), sample.std(ddof=1))))


def main():
    rng = np.random.default_rng(591031)
    errors = []
    for q in (3, 5, 7, 11, 17):
        for sep in (F(1, 2*degree(q)), *(F(1, degree(q))+F(z, q**5) for z in (0, 1, 2, 3))):
            errors.append(optimization(q, sep))
            if q <= 5:
                sigma, weight = draw(q, sep, rng)
                x = rng.standard_normal((3, q**4))@np.linalg.cholesky(sigma).T
                y = x*x/np.mean(x*x)-1
                dense = (np.sum(y*(y@weight))-2*len(x)*np.trace(weight))/8
                np.testing.assert_allclose(score(-13*x, q, sep, chunk=1), dense, atol=1e-11)
    assert max(errors) < 1e-7
    print(len(errors), "optimizer comparisons, max absolute error", max(errors))
    print("10 regular masks, raw profiles, fourth moments and normalized FFT scores passed")
    for z in (0, 2, 3):
        radial(3, z, rng)
    print("q z, scaled quartic variance, prior scale, standardized separation")
    for q in (3, 13, 101, 1009):
        for z in (0, 2, 3):
            d = degree(q)
            b = certificate(q, F(1, d)+F(z, q**5))
            k = b.intensity*d/2
            ell = 2*(int(k)+sqrt(k-int(k)))/d
            lam = 3-.5*(ell+sqrt(q**4*b.diagonal))
            info = float(q**6*b.variance)
            print(q, z, f"{info:.6f} {lam:.6f} {sqrt(info)*(.5/lam)**2:.6f}")
    print("limiting powers", [boundary_power(.05, 1, 3, 100, z) for z in (0, 2, 3, 4)])


if __name__ == "__main__":
    main()
