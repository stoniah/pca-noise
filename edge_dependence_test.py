"""Finite diagnostics for edge-dependence.md. No empirical maximization."""
from math import sqrt

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.special import roots_legendre

from edge_signs import edge, modifiers
from exterior_test import derivatives


def reference(left, right, order, nodes):
    # F = det(I - H_s), derivative matrices computed in exterior_test.
    t, w = roots_legendre(order)
    x = left + (t+1)*(right-left)/2
    w *= (right-left)/2
    _, f, df = np.array([derivatives(s, 1, 1, nodes) for s in x]).T
    assert min(f) > 0
    q = -df/f
    mass = w @ f
    mu = w @ (x*f)/mass
    var = w @ (f*(x-mu)**2)/mass
    info = w @ (f*q*q)
    print("grid", (left, right, order, nodes), "mass, mean, var, I, E[q], E[Xq], efficiency",
          *(f"{v:.10g}" for v in (mass, mu, var, info, w @ (q*f), w @ (x*q*f),
                                  1/(info*var))))
    return PchipInterpolator(x, q), var, info


def samples(n, p, count):
    rng = np.random.default_rng(20261231+n)
    b, h = edge(n, p)
    r = 2/(n+2)
    sd = 2*sqrt(p*(p-1)*(n-1)/(n*n*(n+2)))
    out = []
    for i in range(0, count, 96):
        g = rng.standard_normal((min(count-i, 96), n, p))
        u = g / np.linalg.norm(g, axis=1, keepdims=True)
        c = u.transpose(0, 2, 1) @ u
        x = (np.linalg.eigvalsh(c)[:, -1]-b)/h
        s = ((c*c).sum((1, 2))-p-p*(p-1)/n)/sd
        z = modifiers(u)[0]
        out.append(np.stack([x, s, z]))
    x, s, z = np.hstack(out)
    # E[Z|X] = sqrt(r) E[S|X], with both S and Z exactly standardized.
    return x, sqrt(r)*s, z


def witness(x, y, scale):
    # Estimate E[(test - mean) Y] / sd(test), E[Y]=0 and Var(Y)=1
    # for the target variable. The replacement sqrt(r) S has smaller variance.
    w = (x-x.mean())/x.std()
    cor = w @ y/len(w)
    influence = w*(y-y.mean()) - cor*(1+w*w)/2
    return scale*cor, scale*influence


def run():
    reference(-7, 9, 110, 64)
    score, var, info = reference(-7.8, 11, 150, 88)
    gamma = 0.5
    b = (1+sqrt(gamma))**2
    d = 2*sqrt(2)*(b/gamma)**(1/3)
    print("Asymptotic predictions at aspect 1/2, linear and unrestricted",
          d/sqrt(var), d*sqrt(info))
    for n, count in [(16, 60000), (32, 50000), (64, 30000), (128, 12000)]:
        x, y, z = samples(n, n//2, count)
        q = score(np.clip(x, -7, 9))
        a, b1 = witness(x, y, n**(5/6))
        c, b2 = witness(q, y, n**(5/6))
        direct = witness(q, z, n**(5/6))
        comparisons = [(a, b1), (c, b2), direct, (c-a, b2-b1)]
        print(n, count, "clipped", np.sum((x < -7) | (x > 9)),
              "linear, score, direct score, paired gain",
              *(f"{k:.6f}" for estimate, influence in comparisons
                for k in (estimate, influence.std()/sqrt(count))))


if __name__ == "__main__":
    run()
