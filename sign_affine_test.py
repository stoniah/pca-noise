"""Finite tests of the affine error in edge-sign-affine.md. Needs NumPy and SciPy."""
import numpy as np
from scipy.special import ndtr
from scipy.optimize import linprog, minimize_scalar

from edge_signs import edge, correlation_affine, correlation_terms
from fixed_minimax import distribution


def minimax(order, cutoff):
    """Refine the finite linear program, checking an alternating three-point witness."""
    measure = distribution(order, cutoff)
    grid = np.linspace(-6, 6, 121)
    for _ in range(10):
        f, df = np.array([measure(t)[1:] for t in grid]).T
        basis = np.stack((f, f*grid), axis=1)
        data = np.column_stack((np.vstack((basis, -basis)), -np.ones(2*len(f))))
        lp = linprog([0, 0, 1], A_ub=data, b_ub=np.r_[df, -df],
                     bounds=(None, None), method='highs',
                     options={'primal_feasibility_tolerance': 1e-10,
                              'dual_feasibility_tolerance': 1e-10})
        assert lp.success
        c, r, val = lp.x

        def residual(x):
            _, y, z = measure(x)
            return z-(c+r*x)*y

        error = abs(df-basis @ lp.x[:2])
        peaks = np.flatnonzero((error[1:-1] >= error[2:]) &
                               (error[1:-1] >= error[:-2]))+1
        refined = sorted(minimize_scalar(lambda t: -abs(residual(t)), method='bounded',
                                         bounds=(grid[i]-.11, grid[i]+.11),
                                         options={'xatol': 1e-11}).x for i in peaks)
        pts = [x for x in refined if abs(residual(x)) >= val-1e-7]
        if len(pts) == 3 and max(abs(residual(x)) for x in refined) < val+1e-9:
            a, b, d = pts
            weights = np.array([d-b, a-d, b-a])/[measure(t)[1] for t in pts]
            weights /= np.linalg.norm(weights, 1)
            lower = abs(weights @ [measure(t)[2] for t in pts])
            assert abs(lower-val) < 1e-8 and max(error[[0, -1]]) < val
            return np.r_[lp.x, pts, lower]
        grid = np.unique(np.r_[grid, refined])
    raise ArithmeticError("adaptive grid did not converge")


def trial(rng, n, p, count):
    b, h = edge(n, p)
    m = 2*b*np.sqrt(p/n)
    v = m**2/(h*h*(n-1)*(p*(p-1)/2))
    x = rng.standard_normal((count, n, p))
    y = rng.standard_normal((count, n, p))
    slope, shift = correlation_affine(x)
    first, second = correlation_terms(-x*np.arange(1, p+1))
    change = first*h*(2*b-1-p/n)/m
    np.testing.assert_allclose(slope, np.maximum(.5, 1-change), atol=1e-12)
    np.testing.assert_allclose(shift, first+second, atol=1e-12)
    y /= np.linalg.norm(y, axis=1, keepdims=True)
    yt = y.swapaxes(1, 2)
    root = np.linalg.eigvalsh(yt@y if p <= n else y@yt)[:, -1]
    fresh = (root-b)/h
    transformed = (fresh+shift)/slope
    # F* has marginal F. Center out the linear term using independence and zero means.
    zero_mean = shift+change*fresh
    terms = [slope == .5, first**2/v, second**2/v]
    for t in (-2., 0.):
        z = t-fresh
        phi = np.exp(-z*z/2)/np.sqrt(2*np.pi)
        raw = ndtr(z)-ndtr(t-transformed)-phi*zero_mean
        terms.append(2*raw/v)
    return np.column_stack(terms)


def experiment():
    fits = []
    for order, cutoff in [(32, 18), (52, 23)]:
        fit = minimax(order, cutoff)
        print(order, cutoff, *(f"{v:.9f}" for v in fit), flush=True)
        fits.append(fit)
    np.testing.assert_allclose(*fits, atol=3e-6, rtol=0)
    # Smooth the suggested limiting error -f_1' with a unit Gaussian.
    # Integrate the derivative on the Gaussian side.
    predictions = []
    for order, cutoff, rule in [(32, 18, 60), (52, 23, 100)]:
        measure = distribution(order, cutoff)
        u, w = np.polynomial.legendre.leggauss(rule)
        f = np.array([measure(t)[1] for t in 8*u])
        predictions.append([8*np.dot(w*f, (s-8*u)*np.exp(-(s-8*u)**2/2))/np.sqrt(2*np.pi)
                            for s in (-2., 0.)])
    np.testing.assert_allclose(*predictions, atol=1e-7, rtol=0)
    print("Limiting normalized mean errors", predictions[-1])
    rng = np.random.default_rng(411925)
    for n, p, count in [(8, 4, 131072), (16, 8, 131072), (32, 16, 65536),
                        (64, 32, 32768), (128, 64, 8192), (64, 64, 8192), (32, 64, 16384)]:
        values = np.vstack([trial(rng, n, p, 128) for _ in range(count//128)])
        print(n, p, count, *(f"{a:.5f} ({s:.5f})" for a, s in
              zip(values.mean(0), values.std(0, ddof=1)/np.sqrt(count))), flush=True)


def disjoint(rng, n, p, count):
    """Estimate the four-column coefficient directly and with a sphere control."""
    b, h = edge(n, p)
    m = 2*b*np.sqrt(p/n)
    pairs = p*(p-1)//2
    c = np.sqrt((n+2)/(2*(n-1)))
    alpha = c/(h*np.sqrt(pairs))
    sd = 2*np.sqrt(pairs)/(n*c)
    u = rng.normal(size=(count, n, p))
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    gram = u.swapaxes(1, 2)@u
    eig, vec = np.linalg.eigh(gram)
    top = eig[:, -1]
    fresh = (top-b)/h
    rows = (gram**2).sum(2)
    weight = top**2-top*(rows*vec[:, :, -1]**2).sum(1)
    energy = 4*((eig**3).sum(1)-(rows**2).sum(1))/(n*sd**2)
    kernel = n*c*(gram**2-1/n)
    idx = np.arange(p)
    kernel[:, idx, idx] = 0.
    sums = kernel.sum(2)
    score = sums.sum(1)/(2*np.sqrt(pairs))
    separate = score**2+((kernel**2).sum((1, 2))/2-(sums**2).sum(1))/pairs
    values = []
    for t in (-2., 0.):
        z = t-fresh
        phi = np.exp(-z*z/2)/np.sqrt(2*np.pi)
        direct = separate*(ndtr(z)-.5)
        identity = (score**2-energy)*(ndtr(z)-.5)+alpha*score*weight*phi
        values.extend((direct, direct-identity, identity, -(alpha*m)**2*z*phi))
    return np.column_stack(values)/(alpha*m)**2


def check_disjoint():
    rng = np.random.default_rng(411926)
    for n, p, count in [(16, 8, 131072), (32, 16, 65536), (64, 32, 32768),
                        (128, 64, 8192), (64, 64, 8192), (32, 64, 16384)]:
        values = np.vstack([disjoint(rng, n, p, 128) for _ in range(count//128)])
        print("Disjoint", n, p, count, *(f"{a:.5f} ({s:.5f})" for a, s in
              zip(values.mean(0), values.std(0, ddof=1)/np.sqrt(count))), flush=True)


if __name__ == "__main__":
    experiment()
    check_disjoint()
