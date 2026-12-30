"""Two-column calculations for orbits.md. Uses only the standard library."""
from fractions import Fraction
from math import comb, exp, lgamma, log, pi, sqrt


def harmonics(d, k):
    """Dimension of degree k spherical harmonics on S^(d-1)."""
    return comb(d+k-1, k) - (comb(d+k-3, k-2) if k >= 2 else 0)


def ratios(n, method, through):
    """Exact retained dimension fractions, indexed by positive degree minus one."""
    if n < 4 or through < 1:
        raise ValueError("use n >= 4 and through >= 1")
    if method == "sign":
        d, generators = n, [2]*(n-1)
    elif method == "signed-permutation":
        d, generators = n, range(4, 2*n+1, 2)
    elif method in ("permutation", "permutation-even"):
        d, generators = n-1, range(3, n+1)
    else:
        raise ValueError("unknown group")
    a = [1]+[0]*through
    for degree in generators:
        if degree > through:
            break
        for k in range(degree, through+1):
            a[k] += a[k-degree]
    return [Fraction(0 if method == "permutation-even" and k % 2 else a[k],
                     harmonics(d, k)) for k in range(1, through+1)]


def fourth_moments(n, centered):
    """Mean and variance of sum u_i^4 on the ordinary or centered sphere."""
    d = n-int(centered)
    r = Fraction(d, n)
    mu = 3*r/(d+2)
    # Wick pairings of four copies of each of two Gaussian coordinates.
    s4 = n*r**4 + n*(n-1)*(1-r)**4
    second = (9*n*n*r**4+72*r*r*d+24*s4)/(d*(d+2)*(d+4)*(d+6))
    return mu, second-mu**2


def pair_terms(n, method, x=1.):
    """Return spherical CDF and leading coefficient for sqrt(d)*abs(cosine) <= x.

    The coefficient multiplies the standardized projected pair kernel (variance 1).
    x must be inside the support. SciPy supplies the beta CDF.
    """
    from scipy.special import betainc
    d = n-int(method == "permutation-even")
    if n < 4 or not 0 < x < sqrt(d):
        raise ValueError("use n >= 4 with an interior positive cutoff")
    z = x*x/d
    cdf = betainc(.5, (d-1)/2, z)
    density_scale = exp(lgamma(d/2)-lgamma((d-1)/2)-.5*log(pi))
    b = 2*density_scale*sqrt(z)*(1-z)**((d-1)/2)
    if method == "sign":
        # Integral of (d*t^2-1) against the cosine density.
        return cdf, -b/sqrt(d-1)
    if method not in ("permutation-even", "signed-permutation"):
        raise ValueError("use sign, permutation-even, or signed-permutation")
    # Integrate the fourth zonal polynomial, then project onto a line.
    return cdf, b*(3-(d+4)*z)/((d-1)*(d+1))
