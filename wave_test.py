"""Quadrature and high-precision finite checks for edge-wave.md."""
from math import sqrt, log

import numpy as np
from scipy.special import airy, eval_genlaguerre, gammaln, roots_legendre

from minor_pfaffian import integral, mp, normalizer, threshold


def reference(n, p, s):
    x = threshold(n, p, s)/2
    norm = normalizer(n, p, mp.prec)
    return [integral(n, p, x, one_weight=z)/norm for z in (0, 2)]


def finite(n, p, s):
    u, v = sqrt(n-.5), sqrt(p-.5)
    mu, sigma = (u+v)**2, (u+v)*(1/u+1/v)**(1/3)
    alpha = n-p-1
    log_mag = log(sigma)-alpha*log(2)/2+gammaln((p+1)/2)-gammaln(n/2)
    denom = 4*np.exp(gammaln((p+1)/2)+gammaln((n+1)/2)-gammaln(p/2)-gammaln(n/2))

    def profiles(t):
        x = mu+sigma*t
        assert np.min(x) > 0
        wave = (-1)**(p-1)*np.exp(log_mag+alpha*np.log(x)/2-x/2)
        wave *= eval_genlaguerre(p-1, n-p, x)
        return wave, wave*(2*p+alpha-alpha*(alpha+2)/x)/denom

    return [np.sqrt(np.linalg.det(block)) for block in matrices(s, profiles)]


def matrices(s, profiles):
    nodes, weights = roots_legendre(112)
    t = 20*(nodes+1)
    w = weights*20
    # Extra point at the left endpoint for the last column and bottom entry.
    u = np.r_[t, 0.]
    a, b = profiles(s+u[:, None]+t)
    wave = profiles(s+u)[0]
    primitive = a@w
    k = (a*w)@b.T
    k = (k+k.T-np.outer(wave, b@w))/2
    unit = np.sqrt(w)
    for sign in (1, -1):
        m = np.eye(len(u), dtype=wave.dtype)
        m[:-1, :-1] -= (k[:-1, :-1]+sign*wave[:-1, None]/2)*np.outer(unit, unit)
        m[:-1, -1] = -k[:-1, -1]*unit
        m[-1, :-1] = (1-sign*primitive[:-1])*unit/2
        m[-1, -1] -= sign*primitive[-1]/2
        yield m


def correction(s, tau):
    # Complex step in both input profiles. All tensor products are bilinear.
    step = 1e-14

    def profiles(t):
        a, d, _, _ = airy(t)
        v = -((3*tau+1)*t*a+(2*tau-1)*t*t*d)/5
        return a+1j*step*v, a+1j*step*(v+2*(1-tau)*t*a)

    result = np.sqrt([np.linalg.det(m) for m in matrices(s, profiles)])
    return result.real, result.imag/step


def hankel(s, tau):
    # Independent first correction predicted by Bornemann (6.2a), using
    # determinants of I - sign*H and their analytic derivatives.
    nodes, weights = roots_legendre(84)
    t = 11*(nodes+1)
    unit = np.sqrt(weights*11)
    x = s+t[:, None]+t
    a, ap, _, _ = airy(x)
    laws, coeff = [], []
    for sign in (1, -1):
        root = sign*np.outer(unit, unit)
        m = np.eye(len(t))-root*a
        d = np.linalg.solve(m, root*ap)
        dd = np.linalg.solve(m, x*root*a)
        f = np.linalg.det(m)
        df = -f*np.trace(d)
        ddf = f*(np.trace(d)**2-np.trace(d@d+dd))
        laws.append(f)
        coeff.append(((1-2*tau)*s*s*df+(tau-3)*ddf)/5)
    return laws, coeff


def adjacent(s, g):
    q = sqrt(g)
    tau = 4*q/(1+q)**2
    size = (1+1/q)**(4/3)/4
    first = correction(s, tau)[1]
    slope = correction(s, 1)[1]-correction(s, 0)[1]
    return size*(2*first/3-slope*tau*(1-q)/2)/(g*(1+q))


def superposition():
    # Independent check of both signs by a complex Wishart moment determinant
    # at a common physical threshold. No real Pfaffian is used in this test.
    errors = []
    with mp.workdps(80):
        for p in (4, 5, 12, 13):
            for n in (p, p+1, 2*p):
                nu = n-p
                normalizer = mp.fprod(mp.factorial(i)*mp.factorial(nu+i) for i in range(p))
                for s in (-1, 0, 1):
                    x = threshold(n, p, s)
                    moments = [mp.gammainc(nu+1+j, 0, x) for j in range(2*p-1)]
                    hankel_matrix = mp.matrix([moments[j:j+p] for j in range(p)])
                    target = float(mp.det(hankel_matrix)/normalizer)
                    mu = threshold(n+1, p+1, 0)
                    shifted = float((x-mu)/(threshold(n+1, p+1, 1)-mu))
                    a, b = finite(n, p, s)
                    c, d = finite(n+1, p+1, shifted)
                    errors.append(abs((a*d+b*c)/2-target))
    print(f"{len(errors)} superpositions, maximum difference {max(errors):.2g}")
    assert max(errors) < 1e-9


def run():
    superposition()
    peak = 0.
    for s in (-3, -1, 0, 2):
        for tau in (0.25, 0.5, 0.875, 1):
            values = np.array(correction(s, tau))
            peak = max(peak, np.max(abs(values-hankel(s, tau))))
    print(f"Airy laws and first coefficients, maximum difference {peak:.2g}")
    assert peak < 1e-9

    errors = []
    for s in (-2, 0, 2):
        for p in (4, 5, 10, 11, 24, 25, 48, 49):
            for n in (p, p+1, p+2, 2*p):
                with mp.workdps(110):
                    ref = np.array(reference(n, p, s), float)
                errors.extend(np.abs(finite(n, p, s)-ref))
    print(f"{len(errors)} finite comparisons, maximum difference {max(errors):.2g}")
    assert max(errors) < 1e-9
    print("g  n    minor minus full at s=0 times n^(5/3), plus and minus")
    for g in (1., .5):
        for n in (8, 16, 32, 64, 128):
            p = int(n*g)
            with mp.workdps(210 if p > 64 else 125):
                low = np.subtract(reference(n, p-1, 0), reference(n, p, 0))
            with mp.workdps(260 if p > 64 else 180):
                high = np.subtract(reference(n, p-1, 0), reference(n, p, 0))
                assert max(abs(high-low)) < mp.mpf("1e-23")
                print(g, n, *(f"{float(x)*n**(5/3):+.8f}" for x in high), flush=True)
        print(g, "limit", *(f"{x:+.8f}" for x in adjacent(0, g)), flush=True)


if __name__ == "__main__":
    run()
