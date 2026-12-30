"""Spectral-only audit of finite-sample coefficients and exact risk formulas."""
import numpy as np

from fixed_reference import Scores, draw_spectra, edge, fit


def distances(y, q):
    """Unbiased pair estimates of H, M_j, G_j in O(B log B) for B draws."""
    idx = np.argsort(y)
    y, q = y[idx], q[idx]
    count = len(y)
    dist = (2*np.arange(count)+2-count)*y + y.sum() - 2*y.cumsum()
    H = dist.mean()/(2*(count-1))
    M = (q**2*dist[:, None]).mean(0)/(count-1)-H
    yq = y[:, None]*q
    G = (q*yq.cumsum(0)-yq*q.cumsum(0)).mean(0)/(count-1)
    return H, M, G


def slopes(model, y, q):
    """Two estimates of the true mean slopes divided by asymptotic slopes."""
    n, p = model.n, model.p
    N = n*p
    b, h = edge(n, p)
    gamma = p/n
    mu, tau, a, beta, s = model.constants
    m = 2*np.sqrt(gamma)*b
    d = np.array([2*m/(p*(N+2)*tau*h), p*b*p**3*s/((N+4)*h*gamma**2)])
    direct = (q.T @ (y-y.mean()))/((len(y)-1)*d)
    lam = b+h*y
    second = mu+tau*q[:, 0]
    third = s*q[:, 1]+a*second-beta
    diff = lam-p*second
    ibp2 = np.mean(lam*diff)/m
    ibp3 = (4*p/(6*(N+4)*h*p**3*s*d[1])
            * np.mean(lam*(3*(lam**2-p**2*third)-2*p*a*diff)))
    return np.array([ibp2, ibp3]), direct


def block(model, batch, size, rng):
    y, q = draw_spectra(model, batch, rng)
    H, M, G = distances(y, q)
    V = (M-(size-2)/(size-1)*G+H/(size-1))/size
    gain = model.multipliers*(G-V)
    ibp, direct = slopes(model, y, q)
    return np.r_[ibp, direct-ibp, 1e6*gain, 1e6*(gain.sum()-H/size)]


def run(blocks=96, batch=1024, size=4096):
    rng = np.random.default_rng(7328091)
    print(f"{blocks} x {batch} independent spectra per shape, reference M={size}")
    print("shape | beta/d (IBP) | direct minus IBP | raw vs empirical (2,3)"
          " | raw vs population (combined), gains x 1e6")
    for n, p in ((16, 8), (32, 16), (16, 32), (64, 32), (96, 48), (64, 64)):
        model = Scores(n, p)
        vals = np.array([block(model, batch, size, rng) for _ in range(blocks)])
        avg, se = vals.mean(0), vals.std(0, ddof=1)/np.sqrt(blocks)
        parts = [f"{v:.{k}f} ({s:.{k}f})"
                 for v, s, k in zip(avg, se, (4, 4, 4, 4, 1, 1, 1))]
        print(f"{n}x{p}", " | ".join(parts))


def held_out(n=16, p=8, tables=64, batch=256, size=4096):
    """Direct query loss differences, with standard errors across tables."""
    rng = np.random.default_rng(108361)
    b, h = edge(n, p)
    gains = []
    for _ in range(tables):
        ref = fit(n, p, size, rng)
        mat = rng.standard_normal((batch, n, p))
        top = np.linalg.svd(mat, compute_uv=False)[:, 0]**2
        y = (p*top/(mat**2).sum((1, 2))-b)/h
        raw = ref.baseline + ref.model.signed(mat) @ ref.coefficients.T
        proper = np.stack([ref.cdf(x, weight=1) for x in mat])
        left, right = ref.knots[:-1], ref.knots[1:]
        gaps = right-left
        target = np.clip(right-y[:, None], 0, gaps)

        def loss_reduction(vals):
            u, v = ref.baseline[:-1], vals[:, :-1]
            return ((u-v)*((u+v)*gaps-2*target)).sum(1)

        first = loss_reduction(raw)
        second = loss_reduction(proper)
        assert np.min(second-first) > -1e-10
        changed = np.max(abs(raw-proper), axis=1) > 1e-10
        gains.append([first.mean(), second.mean(), changed.mean()])
    print("Held out: raw gain, projected gain, frequency of changes")
    print("Mean", np.mean(gains, axis=0))
    print("SE  ", np.std(gains, axis=0, ddof=1)/np.sqrt(tables))


def constants(gamma=0.5):
    from scipy.special import roots_legendre
    from fixed_minimax import distribution

    b = (1+np.sqrt(gamma))**2
    sigma = b**(2/3)*gamma**(-1/6)
    rho = 2*(1+gamma)/gamma
    print("Order, cutoff, width, nodes, H*, C, empirical and exact thresholds")
    for order, cutoff, width, count in [(28, 16, 9, 80), (40, 20, 10, 112),
                                        (56, 24, 11, 144)]:
        measure = distribution(order, cutoff)
        nodes, weights = roots_legendre(count)
        F, f, _ = np.array([measure(t*width) for t in nodes]).T
        H = weights @ (F*(1-F))*width
        C = 4*b*b/(sigma**2*gamma)*(weights @ f**2)*width
        print(order, cutoff, width, count, H, C, H/C, H/(rho*C))


if __name__ == "__main__":
    constants()
    run()
    held_out()
