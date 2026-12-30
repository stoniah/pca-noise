"""Stress the gamma velocity and rank-deficient endpoint. NumPy and SciPy."""
import numpy as np
from scipy.integrate import quad
from scipy.special import exp1, gammaincinv
from scipy.stats import norm


def gamma_velocity(a, x):
    # In the integral (2), put s=x*(1-u**(1/a)) to cancel the power
    # at s=x. With v=1-u the remaining singularity at v=0 is logarithmic.
    def integrand(v):
        s = -x*np.expm1(np.log1p(-v)/a)
        if s < 600:
            return np.exp(s)*exp1(s)
        # 1/s - 1/s**2 + 2/s**3 - ... by integration by parts.
        return (1-(1-(2-(6-24/s)/s)/s)/s)/s

    return x/a*quad(integrand, 0, 1, epsabs=1e-14, epsrel=5e-11, limit=200)[0]


def check_velocity():
    errors = []
    for a in (0.25, 0.5, 1, 2, 8, 24, 128, 512, 2048):
        for z in range(-4, 5):
            q = norm.cdf(z)
            x = gammaincinv(a, q)
            d = a*2.0**-13

            def slope(h):
                return (gammaincinv(a+h, q)-gammaincinv(a-h, q))/(2*h)

            ref = (4*slope(d/2)-slope(d))/3
            errors.append(abs(gamma_velocity(a, x)/ref-1))
    print("Gamma comparisons", len(errors), "largest relative error %.3g" % max(errors))
    assert max(errors) < 2e-6


def endpoint(n, reps):
    # The last squared diagonal at t=-1 is set to zero exactly.
    rng = np.random.default_rng(9071+n)
    main = np.arange(n, 0, -1)
    j = np.arange(n-1)
    i = np.arange(n)
    rows, speeds, wider = [], [], []
    for draw in range(reps):
        o, r = np.linalg.qr(rng.standard_normal((n, n)))
        o *= np.sign(np.diag(r))
        u = rng.random(n)
        y = rng.chisquare(main[1:])

        def root(shift):
            a = np.zeros(n)
            keep = main+shift > 0
            a[keep] = 2*gammaincinv((main[keep]+shift)/2, u[keep])
            tr = np.zeros_like(o)
            tr[i, i] = a
            tr[j+1, j+1] += y
            tr[j, j+1] = tr[j+1, j] = np.sqrt(y*a[:-1])
            w = o.T @ tr @ o
            d = np.sqrt(w.diagonal())
            c = w/d[:, None]/d[None, :]
            if shift == 0:
                e, vectors = np.linalg.eigh(c)
                v = vectors[:, -1]/d
                # Scale the squared entries in only the first block.
                # Scaling the whole pencil instead must give zero speed.
                size = int(np.ceil(np.cbrt(n)))
                cols = (np.sqrt(a[:size, None])*o[:size] +
                        np.sqrt(y[:size, None])*o[1:size+1])
                front = cols.T @ cols

                def velocity(part):
                    return v @ part @ v - e[-1]*((v*v) @ part.diagonal())

                speeds.append(velocity(front))
                # A fixed positive exponent loss beta=1/6 in (13).
                width = int(np.ceil(np.sqrt(n)))
                cols2 = (np.sqrt(a[:width, None])*o[:width] +
                         np.sqrt(y[:width, None])*o[1:width+1])
                wider.append(velocity(cols2.T @ cols2))
                assert abs(velocity(w)) < 1e-10
                if draw < 8:
                    def top(step):
                        wt = w+step*front
                        length = np.sqrt(wt.diagonal())
                        return np.linalg.eigvalsh(wt/length[:, None]/length[None, :])[-1]

                    diff = (top(1e-6)-top(-1e-6))/2e-6
                    assert abs(diff-speeds[-1]) < 2e-6
            else:
                e = np.linalg.eigvalsh(c)
            if shift == -1:
                assert abs(e[0]) < 1e-11 and e[1] > 0
            return e[-1], np.sum(c*c)

        top, _ = root(0)
        end, q = root(-1)
        tiny, _ = root(-1+2.0**-36)
        rows.append((n*(end-top), q, abs(end-tiny)))

    s, q, dist = np.asarray(rows).T
    # At effective degree n-1 the expected quadratic trace is exactly 2n.
    z = (q.mean()-2*n)*np.sqrt(reps)/q.std(ddof=1)
    rms = np.mean((s-2)**2)**0.5
    print(f"{n:4} {reps:5} {s.mean():8.4f} {rms:7.4f} {n**(2/3)*rms:7.3f} "
          f"{z:6.2f} {dist.max():9.2g} {sum(s < 0):4} "
          f"{np.mean(speeds):7.4f} {sum(x < 0 for x in speeds):4} "
          f"{np.mean(wider):7.4f} {sum(x < 0 for x in wider):4}")
    assert abs(z) < 5


if __name__ == "__main__":
    check_velocity()
    print("   n  reps    slope     rms  scaled     qZ   maxdiff  neg   speed  neg   wider  neg")
    for args in [(4, 4096), (16, 2048), (32, 1024), (64, 768), (128, 384), (256, 200)]:
        endpoint(*args)
