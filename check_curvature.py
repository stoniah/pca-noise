"""Finite checks for edge-transport.md and permutation-curvature.md."""
from fractions import Fraction as F
from math import comb, factorial


def add(poly, key, value):
    poly[key] = poly.get(key, 0)+value


def kernel_check():
    # Normalization, three vanishing moments and four compact primitives.
    k = {}
    for j in range(5):
        a = (-1)**j*comb(4, j)
        add(k, 2*j, a)
        add(k, 2*j+2, -F(13, 3)*a)

    def integral(p, l):
        return sum(F(2, 1+i+l)*v for i, v in p.items() if not (i+l) % 2)

    z = integral(k, 0)
    k = {i: v/z for i, v in k.items()}
    for j in range(4):
        assert integral(k, j) == int(j == 0)
    assert integral(k, 4) != 0
    # Compare moments of two dilations against all primitive endpoint values.
    for scale in (2, 3, 5, 11):
        for j in range(1, 5):
            def right(u):
                return sum(comb(j-1, l)*(-u)**l*integral(k, l)
                           for l in range(j))/factorial(j-1)
            assert right(F(1, scale)) == right(1)


def laguerre_check(n, p):
    # Two positive roots x>y. The density is proportional to
    # (xy)^a (x-y) exp[-n(x+y)/2]. Check using gap and bottom coordinates.
    a = (abs(n-p)-1)//2
    assert min(n, p) == 2 and a >= 0 and 2*a == abs(n-p)-1

    def mean(poly):
        total = F(0)
        for (i, j), c in poly.items():
            for r in range(i+a+1):
                k = i+j+2*a-r
                total += (c*comb(i+a, r)*factorial(r+1)*F(2, n)**(r+2)
                          * factorial(k)*F(1, n)**(k+1))
        return total

    def mul(f, g):
        out = {}
        for (i, j), c in f.items():
            for (s, t), b in g.items():
                add(out, (i+s, j+t), c*b)
        return out

    def drift(f, d):
        # Independent coordinate velocities x^d, y^d.
        out = {}
        for (i, j), c in f.items():
            add(out, (i+d-1, j), i*c)
            add(out, (i, j+d-1), j*c)
        return out

    count = 0
    for d in (1, 2, 3):
        div = {}
        for key in [(d-1, 0), (0, d-1)]:
            add(div, key, d+a)
        for key in [(d, 0), (0, d)]:
            add(div, key, -F(n, 2))
        for j in range(d):
            add(div, (j, d-1-j), 1)
        z = {(1, 0): 2, (0, 2): -1, (0, 0): 1}
        for _ in range(4):
            adj = mul(z, div)
            for key, value in drift(z, d).items():
                add(adj, key, value)
            for phi in [{(0, 0): 1}, {(1, 0): 1}, {(0, 2): 1, (2, 1): 3}]:
                assert mean(mul(adj, phi)) == -mean(mul(z, drift(phi, d)))
                count += 1
            z = adj
    return count


def exponent_check():
    eps = F(1, 1000)
    near = -F(1, 8)
    width = -F(2, 3)+eps
    mass = 1+F(3, 2)*width
    assert mass < 2*eps
    assert 4*eps+near/2 < 0
    assert -F(1, 2)+eps-(width+near)/2 < 0
    mixed = -1+4*eps+(1+2*eps)/2
    assert 2*mixed <= -1+10*eps
    inverse = -1+4*eps+(1+F(4, 3))/2
    leakage = max(-1+4*eps+(2*eps+F(4, 3))/2, inverse+mixed)
    assert 2*leakage < -F(49, 100)
    assert -F(1, 3)+10*eps+F(2, 10) < 0
    assert -F(4, 10)+20*eps < -F(1, 3)
    assert -F(49, 100)+20*eps < -F(1, 3)
    # A crude first-order smoothing bound loses the required power.
    assert -F(1, 10) > -F(1, 3)


def two_columns(n):
    # Odd entries are divided by E|cos|. Keep even and odd sums separate.
    m = [F(1), F(1)]
    for j in range(7):
        m.append(m[j]*F(j+1, n+j))
    poly = {4: F(1), 2: -F(6, n+4), 0: F(3, (n+2)*(n+4))}
    def moment(j):
        return sum(a*m[k+j] for k, a in poly.items())
    def derivative(j):
        return 2*sum(k*a*(m[k-1+j]-m[k+1+j])
                     for k, a in poly.items() if k)
    assert moment(0) == moment(2) == derivative(1) == 0
    assert moment(4) == F(24*(n-1)*(n+1), n*(n+2)**2*(n+4)**2*(n+6))
    # Both sides have been multiplied by u/(E|cos|)^2.
    direct = -2*moment(1)
    gradient = -2*derivative(0)/(8*(n+2))
    assert direct == gradient == F(2*(n-1), (n+2)*(n+3)*(n+4))


def exact():
    kernel_check()
    exponent_check()
    for n in range(3, 104):
        two_columns(n)
    print("Two-column variance pairing and gradient checked in 101 dimensions")
    count = sum(laguerre_check(n, p) for d in (3, 5, 7) for n, p in ((2, d), (d, 2)))
    print(f"Signed kernel, scale inequalities and {count} ordered Laguerre adjoint integrals passed")


def numerical():
    import numpy as np
    from simulate_edge_permutation import probe
    from edge_permutation import cosine_variance

    rng = np.random.default_rng(128715)

    def speed(y, v, phi):
        w = (v*y)@v.T
        diag = np.diag(w)
        c = w/np.sqrt(np.outer(diag, diag))
        values, vecs = np.linalg.eigh(c)
        r = vecs[:, -1]/np.sqrt(diag)
        return values[-1], np.sum(phi*(v.T@r)**2)-values[-1]*(r*r)@((v*v)@phi)

    count = 0
    for n, p in [(4, 7), (7, 7), (7, 5), (20, 12)]:
        for _ in range(24):
            x = rng.normal(size=(n, p))/np.sqrt(n)
            y, v = np.linalg.eigh(x.T@x)
            y[:max(p-n, 0)] = 0
            k = min(n, p)
            phi = np.zeros(p)
            phi[-k:] = np.exp(-((y[-k:]-y[-1])/0.67)**2)
            center, predicted = speed(y, v, phi)
            t = 1e-5
            fd = sum(c*speed(y+r*t*phi, v, phi)[0] for c, r in
                     [(1, -2), (-8, -1), (8, 1), (-1, 2)])/(12*t)
            np.testing.assert_allclose(predicted, fd, rtol=1e-6, atol=3e-9)
            # Pull back the Gaussian eigenvalue density with a smooth transport.
            # Freeze the cutoff center and take a finite log-Jacobian derivative.
            z = y[-k:]
            f = phi[-k:]
            df = -2*(z-z[-1])*f/0.67**2
            i, j = np.triu_indices(k, 1)
            a = (abs(n-p)-1)/2
            def log_jac(s):
                u = z+s*f
                return (np.log1p(s*df).sum()+a*np.log(u).sum()-n*u.sum()/2
                        + np.log(u[j]-u[i]).sum())
            expected = df.sum()+f@(a/z-n/2)+((f[i]-f[j])/(z[i]-z[j])).sum()
            t = min(1e-5, 1e-4/np.max(f/z))
            approx = (log_jac(t)-log_jac(-t))/(2*t)
            np.testing.assert_allclose(approx, expected, rtol=1e-6, atol=3e-7)
            # Differentiate the quartic pair along the sphere gradient of lambda.
            u = x/np.linalg.norm(x, axis=0)
            direction = np.linalg.svd(u, full_matrices=False)[0][:, 0]
            z = direction@u
            tangent = 2*z*(direction[:, None]-u*z)
            norm = np.sqrt(comb(p, 2)*cosine_variance(n))
            def pair(s):
                w = u+s*tangent
                w /= np.linalg.norm(w, axis=0)
                c = (w.T@w)[np.triu_indices(p, 1)]
                return (c**4-6*c**2/(n+4)+3/((n+2)*(n+4))).sum()/norm
            t = 1e-5
            fd = (pair(t)-pair(-t))/(2*t)
            b = (1+np.sqrt(p/n))**2
            gradient, _, top = probe(u)
            np.testing.assert_allclose(center, top, atol=1e-10)
            pred = gradient*8*(n+2)*4*np.sqrt(3)*b/(n*n*(p/n)**1.5)
            np.testing.assert_allclose(pred, fd, rtol=2e-6, atol=1e-7)
            count += 1
    print(f"Transport speeds, log-Jacobians and quartic gradients checked on {count} matrices")


if __name__ == "__main__":
    exact()
