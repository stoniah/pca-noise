"""Stress test for mixed-gaps.md. NumPy and SciPy, paired Gaussian draws."""
from math import hypot, sqrt

import numpy as np
from scipy.linalg import eigh


def sample(n, p, rng):
    aspect = p/n
    b = (1+sqrt(aspect))**2
    h = b**(2/3)*aspect**(-1/6)*n**(-2/3)
    k2 = (n+2)/((n-1)*p*(p-1))
    scale = k2*2*b*sqrt(aspect)*sqrt(2*aspect)/h
    x = rng.standard_normal((n, p))
    w = x.T@x/n
    diag = w.diagonal()
    c = w/np.sqrt(np.outer(diag, diag))
    y2, y1 = eigh(w, subset_by_index=[p-2, p-1], eigvals_only=True,
                  check_finite=False)
    (l2, l1), eig = eigh(c, subset_by_index=[p-2, p-1], check_finite=False)

    # Disjoint edges, with both orders. D[a,b] sums the edges missing a,b.
    q = c*c - 1/n
    np.fill_diagonal(q, 0)
    d = q.sum(axis=1)
    D = d.sum()/2 - d[:, None] - d[None, :] + q
    R = k2*n*n*(D*q).sum()/2
    m = c*D
    v = (m*c).sum(axis=1)

    def lift(lam, a):
        # Gamma(R,lam)/4 from the tangential derivative of each edge.
        return k2*n*lam*(a@(m@a) - v@(a*a))

    b1, b2 = lift(l1, eig[:, 1]), lift(l2, eig[:, 0])
    gap = (l1-l2)/h
    u = gap*(1-b/l2)/(h*sqrt(2))
    deriv = u/hypot(1, u)
    mixed = deriv*((1-b/l2)*(b1-b2)/h + gap*b*b2/l2**2)/sqrt(2)
    raw = R*h*(hypot(1, u)-1)
    # The leading prediction uses the unnormalized Wishart roots.
    gy, ty = (y1-y2)/h, (y2-b)/h
    profile = gy**2/(sqrt(2)*b)*hypot(1, gy*ty/(sqrt(2)*b))**(-3)
    # A second, exact integration by parts removes a large mean-zero term.
    # Subtract k*S times B and return k^2 times the M-directional derivative.
    diagonal = (c*c).sum(axis=1)
    m1 = l1*(l1-diagonal@(eig[:, 1]**2))
    m2 = l2*(l2-diagonal@(eig[:, 0]**2))
    du = ((1-b/l2)*(m1-m2)/h + gap*b*m2/l2**2)/(sqrt(2)*h)
    ks = k2*n*d.sum()/2
    centered = k2*(m1-m2)/h-ks*gap
    correction = sqrt(2*aspect)*(deriv*centered+k2*gap*du/hypot(1, u)**3)
    plain = (b1-b2)/h
    return np.array([mixed, profile*scale, plain, raw-mixed, R*R*scale,
                     mixed+correction, plain+(b+2*sqrt(aspect))*centered])/scale


def validate():
    """Reconstruct both derivative routes using columnwise finite differences."""
    errors = []
    for n, p in ((7, 5), (10, 10), (8, 15)):
        b = (1+sqrt(p/n))**2
        h = b**(2/3)*(p/n)**(-1/6)*n**(-2/3)
        k2 = (n+2)/((n-1)*p*(p-1))
        scale = k2*2*b*sqrt(p/n)*sqrt(2*p/n)/h
        for seed in range(40):
            args = [50334, seed, n, p]
            obs = sample(n, p, np.random.default_rng(args))*scale
            x = np.random.default_rng(args).standard_normal((n, p))
            x /= np.linalg.norm(x, axis=0)
            c = x.T@x
            dR = np.zeros_like(x)
            dS = np.zeros_like(x)
            ks = 0.
            for i in range(p):
                for j in range(i):
                    d = sum(c[a, t]**2-1/n for a in range(p) if a not in (i, j)
                            for t in range(a) if t not in (i, j))
                    ks += k2*n*(c[i, j]**2-1/n)
                    for a, t in ((i, j), (j, i)):
                        grad = 2*c[a, t]*(x[:, t]-x[:, a]*c[a, t])
                        dR[:, a] += k2*n*d*grad/4
                        dS[:, a] += k2*grad/4

            def values(z):
                u = z/np.linalg.norm(z, axis=0)
                l2, l1 = np.linalg.eigvalsh(u.T@u)[-2:]
                gap = (l1-l2)/h
                a = gap*(1-b/l2)/(sqrt(2)*h)
                return np.array([h*(hypot(1, a)-1), gap,
                                 sqrt(2*p/n)*gap*a/hypot(1, a), (b+2*sqrt(p/n))*gap])

            def diff(v):
                step = 1e-5
                return (values(x+step*v)-values(x-step*v))/(2*step)

            raw = diff(dR)[:2]
            ctrl = raw+diff(dS)[2:]-ks*values(x)[2:]
            errors.extend(abs(np.r_[raw, ctrl]-obs[[0, 2, 5, 6]])/scale)
    print("Finite differences:", len(errors), "maximum scaled discrepancy", max(errors))
    assert max(errors) < 1e-6


def run():
    print("n p draws: mixed, profile, plain gap, direct minus IBP, square of R,"
          " controlled mixed and plain")
    for n, p, count in [(12, 12, 40000), (32, 32, 40000), (64, 64, 30000),
                        (128, 128, 15000), (256, 256, 5000),
                        (128, 64, 20000), (64, 128, 15000), (512, 512, 3000),
                        (768, 768, 1200)]:
        rng = np.random.default_rng([34125, n, p])
        data = np.array([sample(n, p, rng) for _ in range(count)])
        print(n, p, count, *(f"{m:.6f} ({s:.6f})" for m, s in
              zip(data.mean(0), data.std(0, ddof=1)/sqrt(count))), flush=True)


if __name__ == "__main__":
    validate()
    run()
