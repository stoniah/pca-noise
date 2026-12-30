"""Numerical checks of two projections and their edge coefficients. NumPy/SciPy."""
from itertools import permutations, product
from math import comb

import numpy as np
from scipy.special import ndtr

from check_sign_audit import kernel_variances
from edge_signs import correlation_fourth, edge
from sign_profile_test import limiting


def polynomials(c, n):
    """Return J and B/sqrt(n) in the order used in edge-sign-audit.md."""
    p = c.shape[-1]
    off = c - np.eye(p)
    q = off**2-(1-np.eye(p))/n
    pair = q.sum((-2, -1))
    square = off @ off
    tri = (square*off).sum((-2, -1))-3*(p-2)/n*pair-6*comb(p, 3)/n**2
    four = ((square**2+off**4).sum((-2, -1))-2*((off**2).sum(-1)**2).sum(-1)
            -4*(p-3)/n*tri-6*(p-2)*(p-3)/n**2*pair-24*comb(p, 4)/n**3)
    path = ((q.sum(-1)**2).sum(-1)-(q*q).sum((-2, -1))
            -2*(p-2)/(n*(n+2))*pair-4/(n+4)*tri)
    return four, path


def derivative(c, z, n):
    p = c.shape[-1]
    zz = z[:, :, None]*z[:, None, :]
    t = z*z
    dc = 2*(2*zz-c*(t[:, :, None]+t[:, None, :]))
    off = c-np.eye(p)
    q = off**2-(1-np.eye(p))/n
    dq = 2*off*dc
    pair = dq.sum((-2, -1))
    square = off @ off
    tri = 3*(square*dc).sum((-2, -1))-3*(p-2)/n*pair
    four = (4*((square@off+off**3)*dc).sum((-2, -1))
            -4*((off**2).sum(-1)*dq.sum(-1)).sum(-1)
            -4*(p-3)/n*tri-6*(p-2)*(p-3)/n**2*pair)
    path = (2*(q.sum(-1)*dq.sum(-1)).sum(-1)-2*(q*dq).sum((-2, -1))
            -2*(p-2)/(n*(n+2))*pair-4/(n+4)*tri)
    return four, path


def tests():
    rng = np.random.default_rng(515)
    for n, p in ((4, 4), (5, 4), (4, 5)):
        x = rng.normal(size=(n, p))
        b, h = edge(n, p)
        scale = b/(n*h*(p/n)**2.5)
        u = x/np.linalg.norm(x, axis=0)
        # Fix first row and column of the signs by row and column symmetries.
        s = np.ones((2**((n-1)*(p-1)), n, p))
        s[:, 1:, 1:] = np.array(list(product((-1, 1), repeat=(n-1)*(p-1)))).reshape(-1, n-1, p-1)
        draws = s*u
        c = draws.swapaxes(1, 2) @ draws
        j, path = polynomials(c, n)
        actual = np.stack(correlation_fourth(draws*np.arange(1, p+1)), axis=1)
        targets = scale*np.array([j.mean(), 2*path.mean()])
        np.testing.assert_allclose(actual, np.broadcast_to(targets, actual.shape), atol=1e-12)
        # Check the unprojected cycle and mixed harmonic by literal matrix products.
        mat = [np.outer(col, col)-np.eye(n)/n for col in u.T]
        cycle = sum((a@b@c0@d).trace() for a, b, c0, d in permutations(mat, 4))
        mixed = sum((a@b).trace()*(a@d).trace()-2*(b@d).trace()/(n*(n+2))
                    -4*(a@b@d).trace()/(n+4) for a, b, d in permutations(mat, 3))
        np.testing.assert_allclose([j[-1], path[-1]], [cycle, mixed], atol=1e-12)
        eig, vec = np.linalg.eigh(c)
        z = vec[:, :, -1]*np.sqrt(eig[:, -1:])
        v = (draws @ z[..., None])[..., 0]/eig[:, -1:]
        tang = 2*z[:, None, :]*(v[:, :, None]-draws*z[:, None, :])
        def moved(step):
            a = draws+step*tang
            a /= np.linalg.norm(a, axis=1, keepdims=True)
            return np.array(polynomials(a.swapaxes(1, 2) @ a, n))
        np.testing.assert_allclose((moved(1e-5)-moved(-1e-5))/2e-5,
                                   derivative(c, z, n), rtol=2e-7, atol=2e-8)
        print("sign representatives", n, p, len(s), targets, flush=True)


def experiments():
    rng = np.random.default_rng(731526)
    threshold = -1.25
    width = .5
    print("Limiting convolution", limiting(threshold, width))
    for n, p, count in [(8, 4, 65536), (16, 8, 65536), (32, 16, 65536),
                        (64, 32, 32768), (128, 64, 16384), (48, 48, 16384), (24, 48, 16384)]:
        b, h = edge(n, p)
        g = p/n
        v = 2/(n*(n+2))
        v2 = (n-1)*v/n
        tri = v**3*(n-1)*(n+2)*(n-2)*(n+4)/(8*n)
        gram = (n-1)*(n+2)*(n**4+5*n**3-6*n*n-36*n+72)/(16*n*n)
        vj = 192*comb(p, 4)*v**4*gram
        vp = 12*comb(p, 3)*(v2**2-v*v*v2-(4/(n+4))**2*tri)
        s, t = map(float, kernel_variances(n))
        ps, pt = 576*comb(p, 4)*s, 12*comb(p, 3)*t
        factor = b/(n*h*g**2.5)
        rows = []
        for _ in range(count//64):
            x = rng.normal(size=(64, n, p))
            star, mixed = correlation_fourth(x)
            u = x/np.linalg.norm(x, axis=1, keepdims=True)
            c = u.swapaxes(1, 2) @ u
            y, vec = np.linalg.eigh(c)
            t0 = threshold-(y[:, -1]-b)/h
            phi = np.exp(-.5*(t0/width)**2)/(np.sqrt(2*np.pi)*width)
            f = .5-ndtr(t0/width)
            j, path = polynomials(c, n)
            dj, dp = derivative(c, vec[:, :, -1]*np.sqrt(y[:, -1:]), n)
            rows.append(np.column_stack((phi, dj*phi/(8*n*h*factor*vj),
                        dp*phi/((8*n+8)*h*2*factor*vp), j*f/(factor*vj),
                        path*f/(2*factor*vp), j*j/vj, path**2/vp,
                        star**2/(factor**2*ps), mixed**2/(4*factor**2*pt))))
        data = np.vstack(rows)
        diff = data[:, 1:3]-data[:, 3:5]
        err = data.std(axis=0, ddof=1)/np.sqrt(count)
        print(n, p, count, *(f"{a:.5f} ({s:.5f})" for a, s in zip(data.mean(0), err)),
              "z", np.round(diff.mean(0)/diff.std(0, ddof=1)*np.sqrt(count), 2), flush=True)


if __name__ == "__main__":
    tests()
    experiments()
