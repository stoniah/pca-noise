"""Independent nonintegral-index checks for wave-ladder.md. Requires mpmath."""
from fractions import Fraction as Q

from mpmath import mp

from check_branch import stirling
from check_exterior import wave


def whittaker_wave(N, d, X):
    """Normalized phi using positive base integrals then a scalar recurrence.

    At nu equal to the fractional part of N and one less, integrate U
    with parameter 1-nu > 0. Use a power substitution and scale t.
    """
    s = mp.sqrt(X)
    nu = N-int(N)
    power = 2 if nu == mp.mpf(".5") else 4
    assert 0 < nu < 1 and mp.isint(power*nu)

    def start(k):
        a = k+1-nu
        exponent = int(power*a)-1

        def integrand(z):
            t = z**power/s
            log = -(X-d+a)*t + (d-a)*(mp.log1p(t)-t)
            return power*z**exponent*mp.exp(log)

        return mp.quad(integrand, [0, 1, mp.inf])/mp.gamma(a)

    left, curr = start(1), start(0)
    for _ in range(int(N)):
        left, curr = curr, ((X-d-2*nu+1)*curr/s
                            - (nu-1)*(nu-1+d)*left/X)
        nu += 1
    assert nu == N
    log = ((N+d-1)*mp.log(X)-X-mp.loggamma(N+d)-mp.loggamma(N))/2
    return curr*mp.exp(log)


def predicted(x, tau, h, order):
    """From the differential recursion and a separate Stirling computation."""
    f, _, _ = wave(tau, order)
    gamma = stirling(tau, order//3)
    factor = [Q(1)]
    # g * factor^2 = 1 + tau h x
    for j in range(1, order+1):
        a = sum(gamma[k]*factor[i]*factor[j-i-3*k]
                for k in range(j//3+1) for i in range(j-3*k+1)
                if i < j and j-i-3*k < j)
        factor.append(((tau*x if j == 1 else Q(0))-a)/2)
    jets = [mp.airyai(x), mp.airyai(x, 1)]
    for k in range(5*order):
        jets.append(x*jets[k]+k*jets[k-1])

    def real(r):
        return mp.mpf(r.numerator)/r.denominator

    vals = [mp.fsum(real(c)*jets[k] for k, c in row.items()) for row in f]
    return [mp.fsum(real(factor[j-k])*vals[k] for k in range(j+1))*h**j
            for j in range(order+1)]


def trial(size, fraction, mode, x, digits):
    with mp.workdps(digits):
        N = mp.mpf(size)+fraction
        d = (mp.mpf('.375'), 4*N+mp.mpf('.25'), 10**4*N, 10**40*N)[mode]
        n = N+d
        u, v = mp.sqrt(n-.5), mp.sqrt(N-.5)
        mu = (u+v)**2
        sigma = (u+v)*mp.root(1/u+1/v, 3)
        tau, h = 4*u*v/mu, mp.root(1/u+1/v, 3)**4/4
        X = mu+sigma*x
        value = whittaker_wave(N, d, X)/mp.sqrt(tau*h)
        if mode < 2:
            direct = mp.whitw((n+N-1)/2, d/2, X)
            direct /= mp.sqrt(tau*h*X*mp.gamma(n)*mp.gamma(N))
            assert abs(value-direct)*mp.exp(x) < mp.mpf('1e-40')
        series = predicted(x, Q(mp.nstr(tau, 38)), h, 5)
        err = [mp.exp(x)*abs(value-mp.fsum(series[:j+1])) for j in (0, 3, 5)]
        return value, err, h


if __name__ == "__main__":
    with mp.workdps(55):
        for size, fraction in ((32, .5), (96, .5), (256, .5), (96, .25), (96, .75)):
            for mode in range(4):
                data = []
                for x in (-2, 0, 3):
                    a, _, _ = trial(size, fraction, mode, x, 90)
                    b, errors, h = trial(size, fraction, mode, x, 125)
                    data.append(errors + [errors[2]/h**6, mp.exp(x)*abs(a-b)])
                maxima = [max(col) for col in zip(*data)]
                assert maxima[-1] < mp.mpf('1e-40')
                print(size+fraction, mode, *(mp.nstr(v, 6) for v in maxima))
