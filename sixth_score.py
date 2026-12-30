"""Exact residual of the sixth Gram trace. See edge-sixth.md for the two models."""
from fractions import Fraction
from functools import lru_cache
from math import factorial, perm, sqrt


def _pairs(x, axis):
    return (x.sum(axis=axis)**2-(x*x).sum(axis=axis))/2


@lru_cache(None)
def weights(m, centered):
    """Metric on the (6) and (3,3) orbit sums of a trace-free sixth tensor."""
    def partitions(left, cap):
        if not left:
            yield ()
        elif cap:
            for a in range(min(left, cap), 0, -1):
                for rest in partitions(left-a, a):
                    yield (a,) + rest

    def coordinates(shape):
        if shape == (6,):
            return 1, 0
        if shape == (3, 3):
            return 0, 1
        tail = shape[-1]
        assert tail in (1, 2)
        u = v = 0
        for i in range(len(shape)-1):
            t = list(shape[:-1])
            t[i] += tail
            a, b = coordinates(tuple(sorted(t, reverse=True)))
            u -= a
            v -= b
        return u, v

    aa = ab = bb = Fraction(0)
    for shape in partitions(6, 6):
        if len(shape) > m or (not centered and any(i % 2 for i in shape)):
            continue
        mult = factorial(6)
        for k in shape:
            mult //= factorial(k)
        for k in set(shape):
            mult //= factorial(shape.count(k))
        a, b = coordinates(shape)
        c = Fraction(mult, perm(m, len(shape)))
        aa += c*a*a
        ab += c*a*b
        bb += c*b*b
    return aa, ab, bb


def invariants(n, m, p3sq, p4, p6, one=1.0):
    """Power sums to contractions. The last coordinate only applies when centered."""
    r = one*n/m
    fourth = p4-3*r/(n+2)
    a = p6 - 15*r*p4/(n+8) + 30*r*r/((n+8)*(n+4))
    both = p3sq - 9*(p4-one/m)/(n+8) + 12*(r-one/m)/((n+8)*(n+4))
    return fourth, a, (both-a if m == n+1 else 0*a)


def triangle_multiplier(n, m, one=1.0):
    tail = -2*one*n/(m*(n+2))
    peak = one*(n*n-(m-n)**2)/(m*m) + tail

    def trace(k):
        return (m-1)*peak**k + (n*(n+1)//2-m)*tail**k

    return 24*trace(3)/trace(2)**3


def components(data, *, centered=True):
    """Pair and triple parts of the sixth trace after removing its fourth pair.

    Use shape (..., rows, columns). In the centered model subtract each
    column mean and then normalize. False uses uncentered signed permutations.
    """
    import numpy as np

    if np.iscomplexobj(data):
        raise ValueError("use real data")
    x = np.asarray(data, dtype=float)
    if x.ndim < 2 or not np.isfinite(x).all():
        raise ValueError("need a finite matrix or batch")
    m, p = x.shape[-2:]
    n = m-int(centered)
    if n < 3 or p < 2:
        raise ValueError("need intrinsic dimension >= 3 and at least two columns")
    scale = np.abs(x).max(axis=-2, keepdims=True)
    if np.any(scale == 0):
        raise ValueError("zero column")
    x = x/scale
    if centered:
        x = x-x.mean(axis=-2, keepdims=True)
    length = np.linalg.norm(x, axis=-2, keepdims=True)
    if np.any(length == 0):
        raise ValueError("constant column after centering")
    x /= length
    fourth, a, b = invariants(n, m, (x**3).sum(axis=-2)**2,
                              (x**4).sum(axis=-2), (x**6).sum(axis=-2))
    aa, ab, bb = map(float, weights(m, centered))
    pair = 2*(aa*_pairs(a, -1)+bb*_pairs(b, -1)
              + ab*(a.sum(axis=-1)*b.sum(axis=-1)-(a*b).sum(axis=-1)))
    s = fourth.sum(axis=-1)
    triple = (s**3-3*s*(fourth**2).sum(axis=-1)+2*(fourth**3).sum(axis=-1))/6
    if p == 2:
        triple = np.zeros_like(s)
    return pair, triangle_multiplier(n, m)*triple


def residual_shift(data, *, centered=True):
    """Asymptotic displacement in eigenvalue units after exact quartic removal."""
    import numpy as np

    pair, triple = components(data, centered=centered)
    m, p = np.shape(data)[-2:]
    n = m-int(centered)
    gamma = p/n
    return (1+sqrt(gamma))**2*(pair+triple)/(n*gamma**3.5)
