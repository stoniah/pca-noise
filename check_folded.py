"""Independent determinant checks and optional quadrature for the folded laws."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import sqrt


def determinant_trace_series(a, m):
    """E L^m for sign mixtures with correlation I+tA, through t^7.

    Integrate m ordinary Gaussian likelihoods and use the determinant lemma.
    The reduced determinant is det(I-tB) with block B_ij = A_i for i != j
    and zero diagonal blocks. Use traces, independently of Hermite formulas.
    """
    p = len(a)
    signs = [(1,)+s for s in product((-1, 1), repeat=p-1)]
    counts = Counter()
    # The first draw can be fixed by a global diagonal sign change.
    for tail in product(signs, repeat=m-1):
        ss = (signs[0],)+tail
        b = [[(i//p != j//p)*a[i % p][j % p]*ss[i//p][i % p]*ss[i//p][j % p]
              for j in range(p*m)] for i in range(p*m)]
        cols = list(zip(*b))
        cur, tr = b, []
        for k in range(1, 8):
            tr.append(sum(row[i] for i, row in enumerate(cur)))
            if k < 7:
                cur = [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in cur]
        counts[tuple(tr)] += 1
    avg = [F(0)]*8
    for traces, count in counts.items():
        series = [F(1)]
        for k in range(1, 8):
            series.append(sum(traces[j-1]*series[k-j] for j in range(1, k+1))/(2*k))
        for k, val in enumerate(series):
            avg[k] += val*F(count, len(signs)**(m-1))
    return avg


def exact():
    cases = 0
    for p, values in ((2, [1]), (3, [1, -2, 3]), (3, [3, 0, 1]),
                      (4, [1, 2, 0, -1, 1, 3]), (4, [1]*6)):
        a = [[0]*p for _ in range(p)]
        for (i, j), x in zip(combinations(range(p), 2), values):
            a[i][j] = a[j][i] = x
        d2 = sum(v**4 for v in values)
        six = sum(v**6 for v in values)
        tri = sum((a[i][j]*a[j][k]*a[k][i])**2 for i, j, k in combinations(range(p), 3))
        signed = sum(a[i][j]**3*a[i][k]**3*a[j][k] for i in range(p)
                     for j, k in combinations(range(p), 2))
        m2 = determinant_trace_series(a, 2)
        m3 = determinant_trace_series(a, 3)
        assert m2 == [1, 0, 0, 0, d2, 0, 8*tri, 0]
        assert m3 == [1, 0, 0, 0, 3*d2, 0, 30*tri+8*six, 48*signed]
        assert -m2[6]/8+(m3[6]-3*m2[6])/16 == -F(5*tri-4*six, 8)
        cases += 2
        if p <= 3:
            assert determinant_trace_series(a, 4) == [1, 0, 0, 0, 6*d2, 0,
                                                       72*tri+32*six, 192*signed]
            cases += 1
    print("Signed Gaussian determinant series through order seven:", cases)

    # Check the Hermite third moment before orthonormalization.
    h = [F(1), F(0), F(1), F(0), F(3), F(0), F(15)]
    assert sum(F(c)*h[j] for j, c in enumerate([-1, 0, 3, 0, -3, 0, 1])) == 8
    for k in range(2, 17):
        pairs = k*(k-1)//2
        triangles = k*(k-1)*(k-2)//6
        shift = 5*triangles-4*pairs
        assert (shift < 0) == (k <= 4)
    print("Third centered square moment and equal-correlation sign crossover passed")


def pair_tv(n, h, order, subdiv):
    """Approximate the exact two-column overlap integral. See folded-tv.md."""
    import numpy as np
    from scipy.special import roots_hermitenorm, roots_legendre

    q = h/sqrt(n)
    if not (0 < q <= 1/16 and order % 2 == 0):
        raise ValueError("use positive rho^2 up to 1/16 and even quadrature order")
    x, w = roots_hermitenorm(order)
    x, w = x[order//2:], w[order//2:]*sqrt(2/np.pi)
    w /= w.sum()
    i, j = np.triu_indices(len(x))
    prob = w[i]*w[j]*np.where(i == j, 1., 2.)
    a = sqrt(q)*x[i]*x[j]/(1-q)
    ll = (-.5*np.log1p(-q)-.5*q*(x[i]**2+x[j]**2)/(1-q)
          +np.logaddexp(a, -a)-np.log(2.))
    weight = prob*np.exp(ll/2)
    # First interval has most of the overlap. Increase resolution there.
    integral = 0.
    grid, coeff = roots_legendre(12)
    start = 0.
    for end, cells in [(4., 16*subdiv), (20., 12*subdiv),
                       (2*sqrt(n), int(sqrt(n))*subdiv)]:
        assert end > start
        dt = (end-start)/(cells*h)
        t = start/h+dt*(np.arange(cells)[:, None]+.5*(grid+1))
        psi = np.empty(t.size, dtype=complex)
        for offset in range(0, t.size, 96):
            sl = slice(offset, offset+96)
            psi[sl] = np.exp(1j*np.outer(t.ravel()[sl], ll)) @ weight
        integral += .5*dt*np.sum(coeff*(psi.reshape(t.shape)**n).real/(.25+t*t))
        start = end
    return 1-integral/np.pi


def triangle_tv(n, order, end):
    """Direct trivariate likelihood quadrature at h=1 for both triangle signs.

    Finite frequency cutoff. Here the tail is checked by stability only.
    """
    from itertools import combinations_with_replacement
    import numpy as np
    from scipy.special import roots_hermitenorm, roots_legendre, logsumexp
    x, w = roots_hermitenorm(order)
    x, w = x[order//2:], w[order//2:]
    w /= w.sum()
    i, j, k = np.array(list(combinations_with_replacement(range(len(x)), 3))).T
    prob = w[i]*w[j]*w[k]*np.where(i == k, 1, np.where((i == j) | (j == k), 3, 6))
    point = np.stack((x[i], x[j], x[k]), axis=1)
    signed = point[:, None, :]*np.array([(1, a, b) for a, b in product((-1, 1), repeat=2)])
    grid, coeff = roots_legendre(12)
    t = (.25*(np.arange(4*end)[:, None]+.5*(grid+1))).ravel()
    weight = .125*np.tile(coeff, 4*end)/(np.pi*(.25+t*t))
    out = []
    for sign in (-1, 1):
        rho = sign*(3*n)**(-.25)
        cov = np.eye(3)*(1-rho)+rho
        precision = np.linalg.inv(cov)-np.eye(3)
        z = -.5*np.einsum("abi,ij,abj->ab", signed, precision, signed)
        ll = logsumexp(z, axis=1)-np.log(4.)-.5*np.linalg.slogdet(cov)[1]
        psi = np.empty(t.size, dtype=complex)
        for offset in range(0, t.size, 48):
            sl = slice(offset, offset+48)
            psi[sl] = np.exp(np.outer(.5+1j*t[sl], ll)) @ prob
        out.append(1-weight @ (psi**n).real)
    return np.array(out)


def numerical():
    import numpy as np
    from folded_score import score, terms, tv_approx

    rng = np.random.default_rng(7461)
    count = 0
    for k in (1, 2, 3, 4):
        for p in (1, 2, 3, 9, 24, 53):
            for anchors in (0, min(p, k)):
                b = rng.normal(size=(p, k))
                b /= np.linalg.norm(b, axis=1, keepdims=True)
                b *= rng.uniform(.002, .14, size=(p, 1))
                b[:anchors] = np.eye(k)[:anchors]
                info = terms(b)
                np.testing.assert_allclose(info, terms(b, stream=True), rtol=2e-10, atol=1e-14)
                rank = k*(k+1)//2
                a = np.sum(b*b, axis=1)
                assert np.sort(a*a)[::-1][rank:].sum() <= 2*sqrt(rank*info.d2)+1e-14
                x = rng.normal(size=(12, p))
                h = (x*x-1)/sqrt(2)
                w = (b @ b.T)**2
                np.fill_diagonal(w, 0.)
                expected = ((h @ w)*h).sum(axis=1)/2
                np.testing.assert_allclose(score(abs(x), b), expected, atol=2e-14)
                assert abs(score(x[0], b)-expected[0]) < 2e-14
                count += 1
    print("Dense vs streaming score, coefficients and factor tail checks:", count)

    # Independent Gaussian quadrature, including singular covariance matrices.
    from scipy.special import roots_hermitenorm
    nodes, weights = roots_hermitenorm(5)
    keys = np.array(list(product(range(5), repeat=4)))
    z = nodes[keys]
    measure = weights[keys].prod(axis=1)/(2*np.pi)**2
    for i in range(20):
        b = rng.normal(size=(4, 2))
        b /= np.linalg.norm(b, axis=1, keepdims=True)
        b[i % 5:] *= rng.uniform(size=(len(b[i % 5:]), 1))
        cov = b @ b.T
        np.fill_diagonal(cov, 1.)
        eig, vec = np.linalg.eigh(cov)
        l = vec*np.sqrt(np.maximum(eig, 0.))
        x = z @ l.T
        s = score(x, b)
        d2 = terms(b).d2
        np.testing.assert_allclose(measure @ s, d2, atol=1e-12)
        w = cov*cov
        np.fill_diagonal(w, 0.)
        # Build, symmetrize and integrate the fourth and second tensors.
        import itertools
        t = np.einsum("ij,ia,ib,jc,jd->abcd", w/4, l, l, l, l)
        fourth = sum(t.transpose(perm) for perm in itertools.permutations(range(4)))/24
        second = l.T @ (w*cov) @ l
        var = 24*np.sum(fourth**2)+2*np.sum(second**2)
        np.testing.assert_allclose(measure @ (s-d2)**2, var, atol=1e-10)
    print("Gaussian quadrature of score and variance including singular rows passed")
    print("n h leading linearized corrected quadrature resolution_change")
    from math import exp, pi
    for n, h in ((1024, 1.), (4096, .5), (4096, 1.), (4096, 1.5), (16384, 1.)):
        b = np.full(2, (h/sqrt(n))**.25)
        info = terms(b)
        lead = tv_approx(n, info, corrected=False)
        linear = lead-2*h*h*exp(-h*h/8)/sqrt(2*pi*n)
        corr = tv_approx(n, info)
        lo, hi = pair_tv(n, h, 64, 1), pair_tv(n, h, 112, 2)
        assert abs(hi-lo) < 1e-9
        assert abs(linear-hi) < abs(lead-hi)
        print(n, h, *(f"{v:.8f}" for v in (lead, linear, corr, hi)), f"{abs(hi-lo):.2e}")

    print("Triangle n TV-negative TV-positive difference prediction resolution_change")
    for n in (4096, 65536, 1048576):
        lo = triangle_tv(n, 28, 12)
        hi = triangle_tv(n, 44, 20)
        diff = hi[0]-hi[1]
        pred = 72*exp(-1/8)/sqrt(2*pi)*n*(3*n)**(-7/4)
        rho = (3*n)**(-.25)
        approximations = []
        for r in (-rho, rho):
            cov = (1-r)*np.eye(3)+r
            info = terms(np.linalg.cholesky(cov))
            np.testing.assert_allclose(info, [3*r**4, r**6, 3*r**6, 3*r**7],
                                       rtol=1e-10, atol=1e-27)
            approximations.append(tv_approx(n, info))
        assert 0 < diff < 2*pred and approximations[0] > approximations[1]
        assert max(abs(hi-lo)) < 1e-8
        print(n, *(f"{v:.9f}" for v in (*hi, diff, pred)), f"{max(abs(hi-lo)):.2e}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled")
    exact()
