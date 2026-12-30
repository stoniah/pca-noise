"""Sharp boundary calculation for repeated polar blocks, see polar-boundary.md.

The input separation is H / w**2 with w = (b-a)/4. No NumPy needed for
the power formulas, the finite certificate, or the exact null moments.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from math import isfinite, isqrt, sqrt
from operator import index
from statistics import NormalDist


def degree(q):
    q = index(q)
    if q <= 2 or any(q % k == 0 for k in range(2, isqrt(q)+1)):
        raise ValueError("use an odd prime")
    return (q-1)*(q*q+1)


def _power(alpha, a, b, c, t, level):
    if not (all(map(isfinite, (alpha, a, b, c, t, level)))
            and 0 < alpha < 1 and 0 < a < b and c > 0):
        raise ValueError("invalid level, variance bounds, block factor or separation")
    normal = NormalDist()
    w = (b-a)/4
    shift = (w/(b-w*t))**2*sqrt(c*(4*t*t+3*level*level)/8)
    return normal.cdf(normal.inv_cdf(alpha)+shift)


def boundary_power(alpha, a, b, c, z):
    """Limit at H/w**2 = 1/d + z/q**5, fixed real z, blocks/q**6 -> c."""
    if not isfinite(z):
        raise ValueError("use finite z")
    return _power(alpha, a, b, c, 1., max(2., float(z)))


def power_profile(alpha, a, b, c, q, separation):
    """Uniform asymptotic approximation at H/w**2 >= separation, not a finite guarantee."""
    q = index(q)
    d = degree(q)
    separation = F(separation)
    if separation < 0:
        raise ValueError("use a nonnegative normalized separation")
    t = min(1, d*separation)
    z = q**5*(separation-F(1, d))
    return _power(alpha, a, b, c, float(t), float(max(2*t, z)))


@dataclass(frozen=True)
class Certificate:
    q: int
    intensity: F
    diagonal: F
    negative: F
    positive: F
    edge: F
    minimum: F
    variance: F

    def null_moments(self, blocks):
        """Exact mean and variance of the global empirical-scale score, with ridge."""
        m = index(blocks)
        if m < 1:
            raise ValueError("at least one block is required")
        n, d = self.q**4, degree(self.q)
        r = m*n
        eps = F(1, self.q**6)
        k = 2*self.intensity/d+2*self.diagonal+3*eps
        var = m*self.variance + 3*r*(2*eps*self.diagonal+eps**2)/8
        scale4 = F((r+2)*(r+4)*(r+6), r**3)
        return -k*r/(4*(r+2)), (var-k*k*r/(8*(r+2)))/scale4


def certificate(q, separation):
    """Finite quartic optimizer for normalized H, valid until the constant mode ties.

    Fractions are recommended for exact switch points. The weight is determined
    independently of feasibility of the proof's raw profile at small q.
    """
    q = index(q)
    d = degree(q)
    n, h = q**4, q*q-q+1
    separation = F(separation)
    if separation <= 0:
        raise ValueError("use a positive normalized separation")
    first = F(2*(h+2)*n, d*d*(n+2*(d+h)))
    u = min(F(1), separation/(F(1, d)+first*d/n))
    s = separation-u/d
    cutoff = 2*u*q*q/(d*n)
    plus = max(F(), (s-cutoff)*n/(n-1))
    minus = (n*s-(n-d-1)*plus)/d
    edge = 2*u/d**2-minus*h/n+plus*(h-1)/n
    if edge < 0:
        raise ValueError("outside the three branches of the boundary certificate")
    mu = minus-2*u*h/d**2+2*s
    variance = n*(mu*s+2*edge*u/d)/8
    return Certificate(q, u, s, minus, plus, edge, mu, variance)


def score(x, q, separation, *, chunk=256):
    """Global empirical-scale score for the target H/w**2, with q**(-6) ridge.

    Input shape (blocks, q**4) uses the vertex order in polar_power.py.
    Calibrate against independent standard normal vectors of the same shape.
    """
    import numpy as np
    from polar_power import _spectrum

    b = certificate(q, separation)
    q = b.q
    x = np.asarray(x, dtype=float)
    chunk = index(chunk)
    if (chunk <= 0 or x.ndim != 2 or not x.size or x.shape[1] != q**4
            or not np.isfinite(x).all()):
        raise ValueError("use finite data in blocks of q**4 and positive chunk")
    scale = np.max(np.abs(x))
    if not scale:
        raise ValueError("empirical scale is zero")
    energy = np.mean((x/scale)**2)
    d = degree(q)
    eig = _spectrum(q)
    levels = (float(2*b.intensity/d**2)*eig + float(b.negative)*(eig < 0)
              + float(b.positive)*(eig == q-1) + q**(-6))
    value = 0.
    for offset in range(0, len(x), chunk):
        y = (x[offset:offset+chunk]/scale)**2/energy-1
        modes = np.fft.fftn(y.reshape((-1, q, q, q, q)), axes=(1, 2, 3, 4), norm="ortho")
        value += np.sum(abs(modes)**2*levels)
    return (value-2*x.size*(float(b.diagonal)+q**(-6)))/8
