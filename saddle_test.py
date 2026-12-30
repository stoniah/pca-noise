"""Stress the displaced Laguerre circle against a polynomial recurrence.

Uses mpmath. Three radii include the displacement used in the proof.
All errors are absolute, multiplied by exp(x). No interval certification.
"""
from fractions import Fraction

from mpmath import mp

from check_exterior import wave


def laguerre(k, d, x):
    if k < 0:
        return mp.zero
    a, b = mp.zero, mp.one
    for j in range(k):
        a, b = b, ((2*j+1+d-x)*b - (j+d)*a)/(j+1)
    return b


def gamma_shift(z, shift):
    return mp.loggamma(z+shift) + z - (z+shift-mp.mpf('.5'))*mp.log(z) - mp.log(2*mp.pi)/2


def shape(n_levels, mode):
    n = mp.mpf(n_levels)
    return [n-2+mp.mpf('1e-40'), n-1, n, 5*n+mp.mpf('.25'), n*10**40][mode]


def compare(n_levels, mode, digits, nodes, beta):
    with mp.workdps(digits):
        n = shape(n_levels, mode)
        d = n-n_levels
        u, v = mp.sqrt(n-.5), mp.sqrt(n_levels-.5)
        mu = (u+v)**2
        a, c = u/(u+v), v/(u+v)
        delta = mp.root(1/u+1/v, 3)**2
        sigma = 1/(a*c*delta)
        r = c-beta/sigma
        assert 0 < r < c
        log_k = gamma_shift(v*v/2, mp.mpf('.75')) - gamma_shift(u*u/2, mp.mpf('.25'))
        grid = []
        for j in range(nodes//2+1):
            t = mp.j*2*mp.pi*j/nodes
            s = r*mp.exp(t)
            # Retain the argument of s all the way to pi.
            left = mp.log((1-s)/a)
            right = mp.log(r/c)+t
            phi = mu*(s-c) + u*u*left - v*v*right
            weight = 1 if j in (0, nodes//2) else 2
            grid.append((sigma*(s-c), weight*s*mp.exp(phi-(left+right)/2)))
        results = []
        for x in (-3, 0, 3, 12, 8/delta**2):
            X = mu+sigma*x
            E = X/mu
            log_d = d/2*(mp.log(E)-(E-1))-mp.log(E)/2
            d1 = sigma*((d-1)/X-d/mu)/2
            d2 = -(d-1)*(sigma/X)**2/2
            total = [mp.zero]*3
            for z, w in grid:
                y = w*mp.exp(z*x)
                for k, factor in enumerate((1, z+d1, (z+d1)**2+d2)):
                    total[k] += (y*factor).real
            estimate = [s*sigma*mp.exp(log_k+log_d+x)/nodes for s in total]
            k = n_levels-1
            base = ((1-d)*mp.log(2)/2 + mp.loggamma(mp.mpf(n_levels+1)/2)
                    - mp.loggamma(n/2)+(d-1)*mp.log(X)/2-X/2)
            coef = (-1)**k*sigma*mp.exp(base+x)
            poly = [(-1)**j*laguerre(k-j, d+j, X) for j in range(3)]
            slope = ((d-1)/X-1)/2
            curv = -(d-1)/(2*X**2)
            actual = [coef*poly[0], coef*sigma*(poly[1]+slope*poly[0]),
                      coef*sigma**2*(poly[2]+2*slope*poly[1]+(curv+slope**2)*poly[0])]
            results.extend(zip(estimate, actual))
        return results


def remainders(n_levels, mode, pairs):
    # Compare against the separate ODE recurrence at a rounded shape.
    # Both residuals have the SAME h^4 denominator.
    with mp.workdps(75):
        n = shape(n_levels, mode)
        u, v = mp.sqrt(n-.5), mp.sqrt(n_levels-.5)
        tau = Fraction(mp.nstr(4*u*v/(u+v)**2, 45))
        h = mp.root(1/u+1/v, 3)**4/4
        f = wave(tau, 4)[0]
        errors = [0, 0]
        for j, x in enumerate((-3, 0, 3, 12, 2/h)):
            airy = [mp.airyai(x), mp.airyai(x, 1)]
            for k in range(21):
                airy.append(x*airy[k]+k*airy[k-1])
            for s in range(3):
                target = pairs[3*j+s][1]
                terms = [mp.exp(x)*h**i*sum(mp.mpf(b.numerator)*airy[k+s]/b.denominator
                                              for k, b in poly.items())
                         for i, poly in enumerate(f)]
                for i in (0, 1):
                    errors[i] = max(errors[i], abs(target-sum(terms[:4+i]))/h**4)
        return errors


def run():
    worst = [0]*4
    print("N mode coarse fine proof_radius repeat order3/h^4 order4/h^4")
    for n_levels in (32, 127, 256):
        for mode in range(5):
            coarse = compare(n_levels, mode, 105, 256, mp.mpf('1.5'))
            fine = compare(n_levels, mode, 145, 512, mp.mpf('2'))
            displaced = compare(n_levels, mode, 145, 512, mp.mpf('3'))
            errors = (max(abs(a-b) for a, b in coarse),
                      max(abs(a-b) for a, b in fine),
                      max(abs(a-b) for a, b in displaced),
                      max(abs(x-y) for (_, x), (_, y) in zip(coarse, fine)))
            worst = list(map(max, worst, errors))
            err = remainders(n_levels, mode, fine)
            print(n_levels, mode, *[mp.nstr(e, 6) for e in (*errors, *err)])
    print("Maximum errors, three circles and recurrence repeat", *[mp.nstr(e, 8) for e in worst])
    assert all(x < tol for x, tol in zip(worst, (1e-22, 1e-49, 1e-79, 1e-60)))


if __name__ == "__main__":
    run()
