"""Arithmetic and optional numerical checks for edge-density.md."""
from fractions import Fraction as F
from math import comb, prod, sqrt


def _rising(x, k):
    if k < 0:
        return 1/prod(x-i for i in range(1, 1-k))
    return prod((x+i for i in range(k)), start=F(1))


def beta_moment(n, r, i, j):
    return (_rising(F(r, 2), i)*_rising(F(n-r, 2), j)
            / _rising(F(n, 2), i+j))


def by_parts():
    # Fixed background = rank-r projection. T = squared projected length,
    # q = T(1-T), top = 1+sqrt(T). Test (top-1)^(2k) with weight q^(-s).
    count = 0
    for n in (11, 12, 19, 34, 45):
        for r in range(1, n):
            for s in (0, 1, 2):
                if min(r, n-r) <= 2*s:
                    continue
                for k in range(11):
                    slope = 2*k*beta_moment(n, r, k-s, 1-s)
                    div = ((r-2*s)*beta_moment(n, r, k-s, -s)
                           + (4*s-n)*beta_moment(n, r, k+1-s, -s))
                    assert slope + div == 0
                    count += 1
    print(count, "projector beta identities including inverse weights")


def budget():
    # All exponents refer to powers of n. Strict inequalities are required
    # wherever the proof needs a vanishing ratio or a positive tail exponent.
    grid, cut, gap = F(12, 25), F(1, 5), F(69, 100)
    edge, ball, tiny = F(2, 3), F(11, 10), F(1, 1000)
    assert grid < F(1, 2) and 2-F(7, 2)*grid > 0
    assert 2-3*grid > grid and 1-grid > grid
    assert gap > edge and 1-cut-2*tiny > gap
    count = max(1-F(3, 2)*grid+gap, 1-cut/2)
    assert count == F(97, 100) and count < 1-4*tiny
    leakage = 2*(F(1, 2)-tiny-cut)
    rank = F(3, 2)*cut
    assert leakage > rank
    assert 2+rank-2*ball == F(1, 10)
    assert 1+rank-F(1, 100)-ball == F(19, 100)
    assert 2*(1-F(1, 100))-cut > ball
    assert ball-edge > F(2, 5) > F(3, 8)
    assert F(1, 3) < F(3, 8)*F(31, 32)
    assert gap-edge > F(1, 50)
    assert F(1, 50)*F(63, 64) > F(1, 64)
    assert (F(1, 2)+F(1, 64))*F(63, 64) > F(1, 2)
    assert F(5, 6)*F(7, 4)-F(1, 3) == F(9, 8)
    assert 3*(F(1, 2)-F(1, 8)) > 1
    for n in range(11, 131):
        for p in (10, n, 2*n):
            # Square of the ratio of exact to simplified translation.
            ratio2 = 4*F(p, n)/((n-1)*comb(p, 2)) / F(8, n*n*p)
            assert ratio2 == F(n*p, (n-1)*(p-1))
    print("Coupling, ball, averaging and quantile exponent budgets passed")


def numerical():
    import numpy as np
    from edge_signs import edge, leading_shifts, modifiers

    rng = np.random.default_rng(576008)
    total = 0
    for n, p in ((11, 10), (14, 14), (12, 22), (32, 13)):
        for _ in range(12):
            u = rng.normal(size=(n, p))
            u /= np.linalg.norm(u, axis=0)
            a = u @ u.T
            vals, vecs = np.linalg.eigh(a)
            top = vals[-1]
            r = (u*(a @ u)).sum(axis=0)
            w = a @ u-u*r
            q = (w*w).sum(axis=0)
            z = vecs[:, -1] @ u
            m = (top-r)*z**2
            assert np.all(q <= r*(top-r)+1e-11)
            assert m.sum() >= q.min()-1e-11 and m.min() >= -1e-12
            for j in range(p):
                b = a-np.outer(u[:, j], u[:, j])
                beta = np.linalg.eigvalsh(b)[-1]
                assert vals[-2]-1e-11 <= beta <= top+1e-11
                # Recover the one-slot divergence and eigenvalue derivative
                # independently in an orthonormal tangent basis.
                x = u[:, j]
                tangent = np.linalg.qr(x[:, None], mode="complete")[0][:, 1:]
                eps = 2e-6
                def retract(dx):
                    y = (x[:, None] if dx.ndim == 2 else x)+dx
                    return y/np.linalg.norm(y, axis=0)

                def field(y):
                    return b @ y-y*(y*(b @ y)).sum(axis=0)

                def eig(y):
                    return np.linalg.eigvalsh(b+np.outer(y, y))[-1]

                step = eps*tangent
                trace = (tangent*(field(retract(step))-field(retract(-step)))).sum()/(2*eps)
                np.testing.assert_allclose(trace, p-1-n*(r[j]-1), atol=1e-7)
                move = eps*w[:, j]
                directional = (eig(retract(move))-eig(retract(-move)))/(2*eps)
                np.testing.assert_allclose(directional, 2*m[j], atol=2e-7)
                total += 1
            score, _ = modifiers(u)
            b, _ = edge(n, p)
            d = 2*b*sqrt(p/n)/sqrt((n-1)*comb(p, 2))
            ratio = sqrt(n*p/((n-1)*(p-1)))
            np.testing.assert_allclose(score*d, leading_shifts(u)[0]*ratio, atol=1e-12)

    # Exact tied top of a deterministic frame with q_j > 0 for every j.
    # Rotate two copies of a pair of unit vectors into disjoint planes.
    u = np.zeros((4, 4))
    u[0, 0:2] = u[2, 2:4] = np.sqrt(.75)
    u[1, :2] = u[3, 2:] = [0.5, -0.5]
    a = u @ u.T
    r = (u*(a @ u)).sum(axis=0)
    q = ((a @ u-u*r)**2).sum(axis=0)
    assert q.min() > .1
    for col in u.T:
        np.testing.assert_allclose(np.linalg.eigvalsh(a-np.outer(col, col))[-1], 1.5)
    print(total, "column derivatives, divergences and interlacings plus tied frame passed")


if __name__ == "__main__":
    by_parts()
    budget()
