"""Numerical audit of the Laguerre symplectic count near the upper edge.

Compare a scaled path matrix in double precision with independent monomial
integrals at two working precisions. No quadrature or rounding guarantees.
"""
from functools import lru_cache
from math import log, log1p, lgamma, pi, sqrt

import numpy as np
from mpmath import mp
from scipy.special import eval_genlaguerre, gammaincc

from ordered_test import parameters, symplectic


def pfaffian(mat):
    a = mat.copy()
    p = 1.
    for i in range(0, len(a), 2):
        j = i+1
        k = j+np.argmax(np.abs(a[i, j:]))
        if k != j:
            a[[j, k], :] = a[[k, j], :]
            a[:, [j, k]] = a[:, [k, j]]
            p = -p
        pivot = a[i, j]
        if pivot == 0:
            return 0.
        p *= pivot
        h = np.outer(a[i, j+1:]/pivot, a[j, j+1:])
        a[j+1:, j+1:] -= h-h.T
    return p


def gamma_log_density(b, dx):
    if b < 32:
        x = b+dx
        return (b-1)*np.log(x)-x-lgamma(b)
    # Center before evaluating. In particular b+dx may round to b.
    r = dx/b
    rem = 1/(12*b)-1/(360*b**3)+1/(1260*b**5)-1/(1680*b**7)
    def log_minus(x):
        if abs(x) > .25:
            return log1p(x)-x
        return -x*x*sum((-x)**k/(k+2) for k in range(30))
    return -.5*log(2*pi*b)-rem-np.log1p(r)+b*np.array([log_minus(x) for x in r])


@lru_cache(None)
def rule(nodes):
    return np.polynomial.legendre.leggauss(nodes)


def boundary_matrix(n, b, delta, raw):
    """Unscaled gamma-tail overlaps via boundary values, moderate shapes only."""
    x = b+delta
    j = np.arange(2*n)
    if raw:  # Negative control for the unscaled polynomial evaluation.
        psi = eval_genlaguerre(j, b-1, x)*np.exp(gamma_log_density(b, np.array([delta]))[0]/2)
        psi[1:] *= np.sqrt(np.cumprod(j[1:]/(j[1:]-1+b)))
    else:
        psi = waves(n, b, np.array([delta]))[0][:, 0]
    link = np.sqrt(j*(j-1+b))
    minus = link*np.roll(psi, 1)
    t = np.outer(psi, minus)
    u = np.outer(psi, psi)+(t-t.T)/(np.subtract.outer(j, j)+np.eye(2*n))
    u[0, 0] = gammaincc(b, x)
    for i in j[1:]:
        u[i, i] = u[i-1, i-1]-(x*psi[i]*psi[i-1]+u[i, i-1])/link[i]
    return u


def path_count(n, alpha, s, z, nodes=None, width=None, *, raw=False):
    b = alpha+1
    assert b > 0 and n > 0
    m = 2*n+1
    u, v = sqrt(m+b-2.5), sqrt(m-.5)
    sigma = (u+v)*(1/u+1/v)**(1/3)
    delta = 2*m-3+2*u*v+sigma*s
    assert delta+b > 0
    j = np.arange(1, 2*n)
    links = np.sqrt(max(b, 1)*j/(j-1+b))
    d = np.ones(2*n)
    d[0] = 1/links[0]
    for i in range(2, 2*n):
        d[i] = 1/(d[i-1]*links[i-1])
    path = np.diag(np.ones(2*n-1), -1)
    if nodes is None:
        moments = boundary_matrix(n, b, delta, raw)
        tail = (np.diag(links, -1)@moments)*np.outer(d, d)
    else:
        tail = quadrature(n, b, delta, sigma, d, links, nodes, width)
    mat = path+(z-1)*tail
    return (-1)**n*pfaffian(mat-mat.T)


def waves(n, b, dx):
    psi = np.empty((2*n, len(dx)))
    small = None
    if b < 1:
        x = b+dx
        small = np.exp(((b-1)*np.log(x)-x-lgamma(b+1))/2)
        psi[0] = sqrt(b)*small
        psi[1] = -dx*small
    else:
        psi[0] = np.exp(gamma_log_density(b, dx)/2)
        psi[1] = -dx*psi[0]/sqrt(b)
    for i in range(1, 2*n-1):
        psi[i+1] = ((2*i-dx)*psi[i]-sqrt(i*(i-1+b))*psi[i-1])/sqrt((i+1)*(i+b))

    return psi, small


def quadrature(n, b, delta, sigma, d, links, nodes, width):
    t, w = rule(nodes)
    dx = delta+sigma*(1+t)*width/2
    psi, small = waves(n, b, dx)
    a = np.zeros_like(psi)
    a[1:] = (d[1:]*links)[:, None]*psi[:-1]
    if b < 1:
        a[1] = small
    return (a*(w*sigma*width/2))@(d[:, None]*psi).T


def reference(n, alpha, s, z, digits):
    with mp.workdps(digits):
        a = None if alpha is None else mp.mpf(alpha)
        t = parameters(2*n+1, None if a is None else a-1, s)[0]
        return symplectic(n, a, t, mp.mpc(z))


def transform(m, alpha, r):
    # Independent hypergeometric chi functions against integrated monomials.
    # Cancel the common factor exp(-mu*r/2) before comparing.
    size = mp.mpf(m+1)
    n = size+alpha-1
    eta = alpha/2
    ell = size+n-1
    uv = mp.sqrt((size-.5)*(n-.5))
    mu = ell+2*uv
    tau = 4*uv/mu
    eps = (-1)**m
    weight = eps*2**(1-eta)*mp.gamma((size+1)/2)/mp.gamma(n/2)
    actual = weight/mp.mpf(mu)*mp.fsum(
        (-1)**k*mp.binomial(n-1, m-k)*mp.gamma(eta+k+1)
        *(2/(1-r))**(eta+k+1)/mp.factorial(k) for k in range(m+1))

    def product(x):
        mean = 2*mp.gamma((size+1)/2)*mp.gamma((n+1)/2)/(mp.gamma(size/2)*mp.gamma(n/2))
        return (mp.hyp2f1(n/2, size/2, .5, x*x)
                +x*mean*mp.hyp2f1((n+1)/2, (size+1)/2, 1.5, x*x))

    def branch(x, sign):
        p = product(x)
        gz = (2*(1-x*x)*mp.diff(product, x)-ell*x*p)/(2*uv)
        return (2-tau)*p+sign*tau*gz
    rhs = (1+r)**(ell/2)*(branch(r, 1)+eps*branch(-r, -1))/(2*(1-r*r))
    return abs(actual-rhs)/max(1, abs(actual))


def tilted_checks():
    for digits in (95, 140):
        with mp.workdps(digits):
            errors = [transform(m, a, r) for m in (2, 3, 10, 19)
                      for a in map(mp.mpf, ('-.9999999999', '-.5', '0', '.1', '6401'))
                      for r in (mp.mpf(-1)/16, mp.zero, mp.mpf(1)/16)]
            print(digits, "digits,", len(errors), "tilted comparisons, maximum scaled error",
                  mp.nstr(max(errors), 4), flush=True)
            assert max(errors) < mp.mpf('1e-50')


def run():
    tilted_checks()
    # For 10^40 compare to the Gaussian limit only.
    for n, s, z in ((3, -.75, -1+2j), (12, -3, 0), (32, -1, 1+2j)):
        for alpha in (-.999999, 0., 1.5, 6401., 1e40):
            a = None if alpha > 1e30 else alpha
            ref = reference(n, a, s, z, 120+5*n)
            other = reference(n, a, s, z, 180+5*n)
            assert abs(ref-other) < mp.mpf('1e-30')
            low = path_count(n, alpha, s, z, 96, 32)
            high = path_count(n, alpha, s, z, 144, 42)
            err = abs(high-complex(other))
            boundary = None if a is None else abs(path_count(n, alpha, s, z)-complex(other))
            raw = None if a is None else abs(path_count(n, alpha, s, z, raw=True)-complex(other))
            print(n, alpha, high, "difference", f"{abs(low-high):.3g}",
                  "Gaussian" if a is None else "monomial", f"{err:.3g}",
                  "boundary error", boundary, "unscaled error", raw, flush=True)
            assert max(err, abs(low-high)) < 1e-10
            assert boundary is None or boundary < 1e-10


if __name__ == "__main__":
    run()
