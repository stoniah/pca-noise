"""Exact frame algebra and independent numerical checks for imbalance.md."""
from fractions import Fraction
from itertools import product
from math import exp, prod, sqrt
from statistics import NormalDist


def frame_test(r):
    # Rational points on the circle. The identity works at arbitrary angles.
    arg = [Fraction(i+1, 3*r) for i in range(r)]
    c = [(1-x*x)/(1+x*x) for x in arg]
    s = [2*x/(1+x*x) for x in arg]
    mean = prod(c)
    gram = [[0]*r for _ in range(r)]
    weighted = [[0]*r for _ in range(r)]
    for signs in product((-1, 1), repeat=r):
        real, imag = 1, 0
        for co, si, bit in zip(c, s, signs):
            real, imag = real*co-imag*si*bit, imag*co+real*si*bit
        for j in range(r):
            for k in range(r):
                outer = signs[j]*signs[k]
                gram[j][k] += outer
                weighted[j][k] += (real-mean)*outer
    for j in range(r):
        for k in range(r):
            assert gram[j][k] == (2**r if j == k else 0)
            target = 0 if j == k else -mean*s[j]*s[k]/(c[j]*c[k])
            assert weighted[j][k] == 2**r * target


def bound(alpha, a, b, eps, delta):
    normal = NormalDist()
    z = normal.inv_cdf(1-alpha/2)
    d = b-eps
    assert 0 < eps <= (b-a)/3
    kappa = 1-(b-a)*eps*exp(-.5)/(b*d)
    nu = delta*sqrt(b/d)
    multiplier = exp(-nu**2/2)*nu**2*kappa**1.5/(1-kappa)
    def beta(t):
        return normal.cdf(t-z)+normal.cdf(-t-z)
    narrow = 2*normal.cdf(-z/sqrt(kappa))
    gap = (beta(delta)-beta(nu)+multiplier*(alpha-narrow))/(1+multiplier)
    return kappa, nu, multiplier, narrow, gap


def posterior():
    # Integrate the likelihood over the scalar posterior by midpoint rule.
    corr = sqrt(2/3)
    v = 1-.2*exp(-.5)/.8
    kappa = 1-corr**2*(1-v)
    def ratio(z, var):
        return exp((1-1/var)*z*z/2)/sqrt(var)
    normal = NormalDist()
    for z in (-2., 0., .3, 1., 5.):
        approx = 0.
        for i in range(20000):
            t = (i+.5)/1000 - 10
            approx += normal.pdf(t)*ratio(corr*z+sqrt(1-corr**2)*t, v)/1000
        assert abs(approx-ratio(z, kappa)) < 1e-12


if __name__ == "__main__":
    for r in range(2, 9):
        frame_test(r)
    posterior()
    print("Cosine frame verified for ranks 2 through 8, posterior integrals agree")
    result = bound(.05, 1/3, 1., .2, .67)
    assert .00585 < result[-1] < .00586
    print("kappa, shifted mean, multiplier, narrow rejection, lower bound", result)
