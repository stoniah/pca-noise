"""Finite probes for determinant-edge.md. Requires NumPy and SciPy."""
import numpy as np
from scipy.special import gammaincinv, digamma, polygamma
from scipy.stats import norm


def gamma_probes():
    # Differentiate at fixed probability and compare with the chord bounds.
    a = np.array([1.01, 1.25, 2., 4., 9., 16., 100., 500., 2000.])[:, None]
    prob = norm.cdf(np.linspace(-6., 6., 49))[None, :]
    x = gammaincinv(a, prob)
    d = a*1e-5
    v = (gammaincinv(a+d, prob)-gammaincinv(a-d, prob))/(2*d)
    lo, hi = 2*x/(x+a+1), (x+a)/(2*(a-1))
    assert np.all((lo < v) & (v < hi))
    print("Gamma derivative", x.size, "points. Minimum slack %.6g, %.6g" %
          ((v-lo).min(), (hi-v).min()))


def sample(n, p, count, rng, step):
    # The same independent uniforms, subdiagonal and Haar matrix at each t.
    a = rng.standard_normal((count, p, p))
    o, r = np.linalg.qr(a)
    o *= np.sign(np.diagonal(r, axis1=-2, axis2=-1))[:, None, :]
    u = rng.random((count, p))
    sub = np.sqrt(rng.chisquare(np.arange(p-1, 0, -1), size=(count, p-1)))
    i = np.arange(p)
    j = np.arange(p-1)

    def evaluate(t):
        nu = n+t
        main = 2*gammaincinv((nu-i)/2, u)
        tmat = np.zeros_like(o)
        tmat[:, i, i] = main
        tmat[:, j+1, j+1] += sub**2
        tmat[:, j, j+1] = tmat[:, j+1, j] = sub*np.sqrt(main[:, :-1])
        w = (o.swapaxes(-1, -2) @ tmat @ o)/nu
        diag = np.diagonal(w, axis1=-2, axis2=-1)
        logdet = np.log(main/nu).sum(axis=1)-np.log(diag).sum(axis=1)
        c = w/np.sqrt(diag[:, :, None]*diag[:, None, :])
        return np.linalg.eigvalsh(c)[:, -1], logdet, (c*c).sum(axis=(1, 2))

    root, score, trace2 = evaluate(0.)
    plus, _, t2 = evaluate(step)
    v = (evaluate(0.001)[0]-evaluate(-0.001)[0])/0.002
    return np.stack((root, score, trace2, v, (plus-root)/step, t2))


def probe(n, p, reps, step, seed):
    rng = np.random.default_rng(seed)
    size = min(128, 2**19//(p*p))
    lam, ell, s2, v, w, shifted2 = np.concatenate([
        sample(n, p, min(size, reps-k), rng, step) for k in range(0, reps, size)
    ], axis=1)
    a = (n-np.arange(p))/2
    mean = np.sum(digamma(a)-digamma(n/2))
    variance = np.sum(polygamma(1, a)-polygamma(1, n/2))
    assert abs(ell.mean()-mean) < 6*np.sqrt(variance/reps)
    for data, nu in [(s2, n), (shifted2, n+step)]:
        expected = p+p*(p-1)/nu
        assert abs(data.mean()-expected) < 6*data.std()/np.sqrt(reps)

    # The likelihood score in the original degree parameter is ell/2.
    # Split the sample in independent pairs for an unbiased covariance.
    def score_difference(y, dy):
        return ((ell[::2]-ell[1::2])*(y[::2]-y[1::2])/4 -
                (dy[::2]+dy[1::2])/2)

    r = np.sqrt(p/n)
    b = (1+r)**2
    h = b**(2/3)*r**(-1/3)*n**(-2/3)
    target = r*(1+r)
    z = -1.-(lam-b)/h
    rows = (score_difference(lam, v),
            score_difference(norm.cdf(z), -norm.pdf(z)*v/h))

    def statistic(x):
        return x.mean()/(x.std(ddof=1)/np.sqrt(len(x)))

    zm, zs = (statistic(x) for x in rows)
    # Positive entries in the final column violate samplewise monotonicity.
    print(f"{n:4} {p:4} {reps:6} {step:6.2f} {target:7.4f} {-n*v.mean():7.4f} "
          f"{-n*w.mean():7.4f} {n*w.std(ddof=1):7.4f} {zm:6.2f} {zs:6.2f} "
          f"{(w > 0).sum():5}")


if __name__ == "__main__":
    gamma_probes()
    print("   n    p   reps   step  target  deriv.  finite      sd   meanZ probeZ  incr")
    for args in [(4, 4, 16000, 1.), (12, 6, 16000, 1.), (32, 16, 8192, 1.),
                 (64, 32, 4096, 1.), (128, 64, 1536, 1.), (256, 128, 384, 1.),
                 (32, 32, 4096, -0.95), (64, 64, 1536, -0.95),
                 (128, 128, 384, -0.95), (128, 127, 384, 1.)]:
        probe(*args, 5867+args[0]+3*args[1])
