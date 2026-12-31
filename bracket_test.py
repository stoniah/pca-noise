"""Independent Airy check for exterior-bracket.md. Uses NumPy and SciPy."""
from functools import lru_cache
from math import factorial

import numpy as np
from numpy.polynomial.legendre import legvander
from scipy.special import airy, roots_legendre

from check_bracket import interpolate
from check_exterior import apply_field


def pf(matrix):
    # Skew elimination with row and column pivoting. All products are bilinear.
    a = matrix.copy()
    p = 1
    while len(a):
        k = 1+np.argmax(abs(a[0, 1:]))
        if a[0, k] == 0:
            return 0
        if k != 1:
            a[[1, k], :] = a[[k, 1], :]
            a[:, [1, k]] = a[:, [k, 1]]
            p = -p
        p *= a[0, 1]
        z = np.outer(a[0, 2:]/a[0, 1], a[1, 2:])
        a = a[2:, 2:]-(z-z.T)
    return p


def hankel(s):
    t, h = roots_legendre(104)
    x, u = 14*(1+t), np.sqrt(14*h)
    a, d = airy(s+x[:, None]+x)[:2]
    lam, v = np.linalg.eigh(a*np.outer(u, u))
    diag = np.diag(v.T@(d*np.outer(u, u))@v)

    def evaluate(w):
        f = 1-w*lam
        head = np.cumprod(np.r_[1, f[:-1]])
        tail = np.cumprod(np.r_[1, f[:0:-1]])[::-1]
        return f.prod(), -w*sum(head*tail*diag)
    return 1/lam[-1], evaluate


@lru_cache(None)
def jets(s, w, size, radius):
    # Taylor polynomial through 8 in each entry. Its determinant has degree
    # at most 8*size, so there is no aliasing in exact arithmetic.
    nodes, weights = roots_legendre(size)
    t, u = 12*(1+nodes), np.sqrt(12*weights)
    x = s+t[:, None]+t
    waves = list(airy(x)[:2])
    for k in range(7):
        waves.append(x*waves[k]+k*waves[k-1])
    kernel = [-w*np.outer(u, u)*a/factorial(i) for i, a in enumerate(waves)]
    kernel[0] += np.eye(size)
    samples = 8*size+1
    vals = []
    for z in radius*np.exp((2j*np.pi/samples)*np.arange(samples)):
        m = kernel[-1]
        for a in kernel[-2::-1]:
            m = a+z*m
        vals.append(np.linalg.det(m))
    coeff = np.fft.fft(vals)/samples
    return [a*factorial(i)/radius**i for i, a in enumerate(coeff[:9])]


def forms(s, w, n, length):
    # Orthonormal Legendre projection. The sign form is integrated exactly.
    t, h = roots_legendre(2*n+12)
    x, h = s+length*(1+t)/2, h*length/2
    i = np.arange(n)
    norm = np.sqrt((2*i+1)/length)
    proj = (legvander(t, n-1)*norm).T*h
    jj = np.diag(length/np.sqrt((2*i[:-1]+1)*(2*i[:-1]+3)), -1)
    j = np.zeros((n+1, n+1))
    j[:-1, :-1] = jj-jj.T
    j[0, -1], j[-1, 0] = np.sqrt(length), -np.sqrt(length)
    eps = np.r_[(-1)**i*norm, 0]
    mu = np.r_[np.sqrt(length), np.zeros(n-1), -1]

    # D = Ai' diamond Ai - Ai diamond Ai' by a separate quadrature.
    u, g = roots_legendre(96)
    a, b = airy(x[:, None]+12*(u+1))[:2]
    kernel = (proj@b*(12*g))@(proj@a).T
    waves = list(airy(x)[:2])
    for k in range(7):
        waves.append(x*waves[k]+k*waves[k-1])
    v = np.array([np.r_[w*(proj@vec)/2, int(k == 0)] for k, vec in enumerate(waves)])
    c = np.zeros_like(j, dtype=np.result_type(w, float))
    c[:-1, :-1] = w*w*(kernel-kernel.T)/4
    c[:-1, -1] = -v[0, :-1]
    c[-1, :-1] = v[0, :-1]
    return c, j, eps, mu, v


def evaluate(s, w, n, length, exp, ops, target):
    c, j, eps, mu, v = forms(s, w, n, length)
    dim = len(j)
    eye = np.eye(dim)
    sign = (-1)**(dim*(dim-1)//2)

    @lru_cache(None)
    def value(p, direction=0):
        m = j
        if direction:
            u = mu.copy()
            u[-1] = direction
            inc = np.outer(eps, u)
            m = m+(inc-inc.T)
        # Pfaffian bordered with specified unpaired columns. No inverse at zeros.
        r = v[list(p)]
        blank = np.zeros_like(r)
        a = np.block([[c, eye, r.T], [-eye, -m, blank.T],
                      [-r, blank, np.zeros((len(p), len(p)))]])
        return sign*(-1)**(len(p)//2)*pf(a)

    def deriv(p):
        return value(p, -1)-value(p)

    errors = []
    for p in ((), (0, 1), (1, 2), (0, 1, 2, 3)):
        for r in range(3):
            lhs = sum(b*value(q) for q, b in apply_field(r, {p: 1}).items())
            errors.append(abs(lhs-s**r*deriv(p)))
    discrepancies = []
    for x, op in zip(exp[1:], ops[1:], strict=True):
        lhs = sum(b*value(q) for q, b in x.items())
        rhs = sum(b*s**p*target[k] for (p, k), b in op.items())
        discrepancies.append(abs(lhs-rhs))
    return (value(()), deriv(()), max(errors), abs(value((), 1)-value((), -1)),
            discrepancies)


def run():
    exp, ops, _ = interpolate(2**-0.5, 4)
    for n, length, size, radius in ((24, 18, 54, 1.15), (44, 22, 72, 1.35)):
        peak = np.zeros(3)
        orders = np.zeros(4)
        worst = 0
        roots = []
        for s in (-4, -2, 0.5):
            root, ref = hankel(s)
            for w in (-1, 1, 0.6+0.9j, root):
                f, d = ref(w)
                target = jets(s, w, size, radius)
                val, slope, error, defect, diffs = evaluate(s, w, n, length, exp, ops, target)
                orders = np.maximum(orders, diffs)
                peak = np.maximum(peak, [abs(f-val), abs(d-slope), error])
                worst = max(worst, defect)
                if w == root:
                    roots.append((s, root, d, abs(val), abs(d-slope)))
        print(n, length, "value, derivative, bracket", *(f"{v:.4g}" for v in peak),
              "wrong border", f"{worst:.4g}")
        print("Pulled orders 1 to 4", *(f"{v:.4g}" for v in orders))
        print("s, w, reference derivative, absolute value and derivative error at zeros")
        for record in roots:
            print(*(f"{v:.7g}" for v in record))
        assert worst > 0.1
        if n == 44:
            assert max(peak) < 2e-8 and max(orders) < 1e-8


if __name__ == "__main__":
    run()
