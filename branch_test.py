"""Positive hypergeometric sums versus the tilted Laguerre coefficient."""
from fractions import Fraction

from mpmath import mp

from check_exterior import wave
from exterior_test import tilted


def number(x):
    return mp.mpf(x.numerator)/x.denominator


def mgf(n, p, rho):
    # Gauss's second summation normalizes the hypergeometric function at 1/2.
    a = mp.mpf(n+1)/2
    b = mp.mpf(p+1)/2
    c = mp.mpf(n+p+1)/2
    return mp.hyp2f1(n, p, c, (1+rho)/2)*mp.beta(a, b)*mp.gamma(c+.5)/(mp.sqrt(mp.pi)*mp.gamma(c))


def test(n, p, digits):
    with mp.workdps(digits):
        u, v = mp.sqrt(n-.5), mp.sqrt(p-.5)
        mu, sigma = (u+v)**2, (u+v)*mp.root(1/u+1/v, 3)
        tau, h = 4*u*v/mu, mp.root(1/u+1/v, 3)**4/4
        ell = n+p-1
        b = 4*mp.gamma(mp.mpf(n+1)/2)*mp.gamma(mp.mpf(p+1)/2)
        b /= mp.gamma(mp.mpf(n)/2)*mp.gamma(mp.mpf(p)/2)
        sign = (-1)**(p-1)
        shape = Fraction(mp.nstr(tau, 38))
        waves = wave(shape, 5)[:2]

        def predict(t):
            return [mp.exp(t**3/3)*sum(number(x)*(-t)**k*h**j for j, a in enumerate(f)
                                        for k, x in a.items()) for f in waves]

        def single(t):
            rho = 2*t/sigma
            c = mp.exp(-mu*rho/2)*(1+rho)**(mp.mpf(ell)/2)
            m = mgf(n, p, rho)
            return c*m, c*((1-rho**2)*mgf(n+1, p+1, rho)-ell*rho*m/b)

        errors = []
        for t in (h, 3*h, mp.mpf('.5')):
            rho = 2*t/sigma
            d = mp.exp(-mu*rho+ell*mp.atanh(rho))
            weights = (sign*d, -sign*d)

            def combine(fn):
                return [x+w*y for x, w, y in zip(fn(t), weights, fn(-t))]

            direct = tilted(n, p, t, digits)
            exact = combine(single)
            assert max(abs(x-y) for x, y in zip(exact, direct)) < mp.mpf('1e-45')
            assert abs(sum(x*y for x, y in zip(single(t), reversed(single(-t))))-2) < mp.mpf('1e-45')
            distance = lambda a: max(abs(x-y) for x, y in zip(exact, a))
            base = distance(predict(t))
            both = distance(combine(predict))
            if t == h:
                g3 = 4-4*tau+tau**2/2

                def layer(t):
                    a = t/h
                    return (1+h**3*(a**3/3+(tau-1)*a**2+g3*a/2),
                            1+h**3*(a**3/3+(1-tau)*a**2+(tau**2-g3)*a/2))

                first = distance(combine(layer))
                assert base > .35 and first < 1e-4
                errors.extend((base, first))
            assert both < 1e-6
            errors.append(both)
        return errors


def laguerre(m, d, x):
    a, b = mp.zero, mp.one
    for k in range(m):
        a, b = b, ((2*k+1+d-x)*b-(k+d)*a)/(k+1)
    return b


def spatial(p, kind, digits):
    # Evaluate a genuine Laguerre polynomial, including noninteger parameters.
    with mp.workdps(digits):
        n = p if kind == 0 else p**3+mp.mpf('.5') if kind == 1 else p*10**20
        n = mp.mpf(n)
        d = n-p
        u, v = mp.sqrt(n-.5), mp.sqrt(p-.5)
        mu, sigma = (u+v)**2, (u+v)*mp.root(1/u+1/v, 3)
        tau, h = 4*u*v/mu, mp.root(1/u+1/v, 3)**4/4
        shape = Fraction(mp.nstr(tau, 38))
        f, q, _ = wave(shape, 6)
        ell = n+p-1
        b = 4*mp.exp(mp.loggamma(mp.mpf(p+1)/2)+mp.loggamma((n+1)/2)
                     -mp.loggamma(mp.mpf(p)/2)-mp.loggamma(n/2))
        errors = []
        for s in (-3, 0, 2, 8):
            x = mu+sigma*s
            logscale = ((1-d)*mp.log(2)/2+mp.loggamma(mp.mpf(p+1)/2)-mp.loggamma(n/2)
                        +(d-1)*mp.log(x)/2-x/2)
            scale = (-1)**(p-1)*sigma*mp.exp(logscale)
            value = scale*laguerre(p-1, d, x)
            slope = sigma*((d-1-x)*value/(2*x)-scale*laguerre(p-2, d+1, x))
            second = (ell-(d**2-1)/x)*value/b
            if kind == 2:
                # Direct Hermite comparison in the physicists' convention.
                y = (2*v+s/mp.root(v, 3))/mp.sqrt(2)
                hermite = mp.hermite(p-1, y)*mp.exp(-y*y/2)
                hermite /= mp.sqrt(mp.sqrt(mp.pi)*2**(p-1)*mp.factorial(p-1))
                ratio = mp.gamma(mp.mpf(p+1)/2)/mp.gamma(mp.mpf(p)/2)
                limit = mp.sqrt(ratio)*hermite/mp.root(v, 3)
                assert abs(value-limit) < mp.mpf('1e-8')
            a = [mp.airyai(s), mp.airyai(s, 1)]
            for j in range(5*(len(f)-1)):
                a.append(s*a[j]+j*a[j-1])
            for data, shift, target in ((f, 0, value), (f, 1, slope), (q, 0, second)):
                terms = [sum(number(c)*a[k+shift] for k, c in poly.items()) for poly in data]
                pred = sum(h**j*v for j, v in enumerate(terms[:6]))
                residual = (target-pred)/h**6
                errors.append((mp.exp(s)*abs(residual), mp.exp(s)*abs(residual-terms[6])))
        return tau, tuple(map(max, zip(*errors)))


def run():
    print("n N   t=h (single, layer, both)   t=3h (both)   t=1/2 (both)")
    for n, p in ((63, 63), (64, 64), (64, 63), (65, 63), (128, 128),
                 (128, 127), (256, 64), (512, 128)):
        a, b = test(n, p, 100+p), test(n, p, 160+p)
        assert max(abs(x-y) for x, y in zip(a, b)) < mp.mpf('1e-45')
        print(n, p, *(mp.nstr(x, 5) for x in b), flush=True)
    print("N, shape index, tau, max weighted errors / h^6 after orders five and six")
    for p in (32, 63, 128, 256):
        for kind in range(3):
            tau, a = spatial(p, kind, 100)
            _, b = spatial(p, kind, 150)
            assert max(abs(x-y) for x, y in zip(a, b)) < mp.mpf('1e-40')
            print(p, kind, mp.nstr(tau, 5), *(mp.nstr(x, 7) for x in b), flush=True)


if __name__ == "__main__":
    run()
