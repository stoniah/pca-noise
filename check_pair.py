"""Exact finite checks for pair-sphericity.md and polar-mixture.md."""
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import product

from check_overlap import det, mul, trace


def connections(q):
    """Odd prime q. Nonzero zeros of an elliptic form in four variables."""
    squares = {i*i % q for i in range(q)}
    c = next(i for i in range(1, q) if i not in squares)
    return [(x, y, z, t) for x, y, z, t in product(range(q), repeat=4)
            if (x or y or z or t) and (x*y+z*z-c*t*t) % q == 0]


def check_graph(q):
    points = connections(q)
    support = set(points)
    diff = Counter(((x-a) % q, (y-b) % q, (z-c) % q, (t-d) % q)
                   for x, y, z, t in points for a, b, c, d in points)
    n, k = q**4, (q-1)*(q*q+1)
    assert len(support) == k and len(diff) == n
    for v, count in diff.items():
        assert count == (k if not any(v) else q-2 if v in support else q*(q-1))
    # A^2 = (k-mu) I + (lambda-mu) A + mu J.
    r, s = q-1, -q*q+q-1
    assert r+s == q-2-q*(q-1) and r*s == q*(q-1)-k
    g = Q(k+(n-1)*r, r-s)
    assert g.denominator == 1
    pos = k*k+(n-1-g)*r*r
    neg = g*s*s
    assert pos+neg == n*k and pos <= 2*q**6
    # Compare E[(tr AB)^2]+2 E[tr(ABAB)] before and after compensation.
    # Diagonal of the negative part is constant by translations.
    diag = -s*g/n
    corrected = 4*pos+8*n*diag**2
    assert corrected <= 12*pos
    print("q, order, degree, positive energy, corrected/raw",
          q, n, k, int(pos), float(corrected/(4*n*k)))


def check_diagonal():
    # A four-cycle has negative part vv^T/2, v alternating +1,-1.
    # Independent edge signs and one diagonal sign give D=2*A_minus.
    def matrices(compensate):
        for bits in product((-1, 1), repeat=4+int(compensate)):
            x = [[0]*4 for _ in range(4)]
            for i in range(4):
                x[i][(i+1) % 4] = x[(i+1) % 4][i] = bits[i]
                if compensate:
                    x[i][i] = (-1)**i*bits[-1]
            yield x
    for use in (False, True):
        sample = list(matrices(use))
        a, b = 0, 0
        powers = Counter()
        scale = 100**2
        for x, y in product(sample, repeat=2):
            z = mul(x, y)
            a += trace(z)**2
            b += trace(mul(z, z))
            powers[det([[scale*(i == j)-v for j, v in enumerate(row)]
                        for i, row in enumerate(z)])] += 1
        count = len(sample)**2
        expected = 4*4+2*4 if use else 4*8
        assert Q(a+2*b, count) == expected
        # Here D has diagonal one, while the negative part has diagonal 1/2.
        with localcontext() as ctx:
            ctx.prec = 45
            for samples in (1, 2):
                second = sum(n*(Decimal(scale**2)/Decimal(d).sqrt())**samples
                             for d, n in powers.items())/count
                approx = Decimal(samples**2*a+2*samples*b)/(8*count)
                scaled = (second-1)*scale**2
                assert abs(scaled-approx) < Decimal(".0001")
                print("diagonal, samples, scaled chi-square, leading term",
                      use, samples, float(scaled), approx)
    print("Exact quartic contraction for both cycle priors passed")


def numerical():
    import numpy as np
    from pair_sphericity import design_weight, positive_part, pvalue, score

    rng = np.random.default_rng(952)
    # Integrate the score at the true scale and check the plug-in identity.
    nodes, weights = np.polynomial.hermite_e.hermegauss(5)
    ix = np.array(list(product(range(5), repeat=3)))
    measure = weights[ix].prod(axis=1)/(2*np.pi)**1.5
    for j in range(12):
        trial = np.random.default_rng(118+j)
        a = trial.normal(size=(3, 3))
        c = a @ a.T
        b = trial.normal(size=(3, 3))
        cov = np.eye(3)+b @ b.T
        x = nodes[ix] @ np.linalg.cholesky(cov).T
        lam = np.trace(cov)/3
        s = cov-lam*np.eye(3)
        z = x*x-lam
        stat = np.sum((z @ c)*z, axis=1)-4*lam*(z @ c.diagonal())-2*lam**2*np.trace(c)
        assert np.isclose(stat @ measure, s.diagonal() @ c @ s.diagonal()+2*np.sum(c*s**2))
        t = np.mean(x*x, axis=1)
        diff = t-lam
        update = (-2*diff*(z @ c).sum(axis=1)-4*diff*(z @ c.diagonal())
                  +diff**2*(c.sum()+2*np.trace(c)))
        assert np.allclose((score(x, c)*t**2)[t > 0], (stat+update)[t > 0])
    print("Gaussian quartic means and plug-in identities passed")
    for n in (3, 10, 23):
        for _ in range(100):
            a = rng.lognormal(0, 2, (n, n))*(rng.random((n, n)) < .25)
            w = a+a.T
            w[0, 1] = w[1, 0] = 1
            p = positive_part(w)
            diag = np.maximum(0, np.diag(p))
            den = np.sqrt(np.outer(diag, diag))
            j = np.linalg.norm(p)
            cube = np.sum(np.divide(w**3, den, out=np.zeros_like(w), where=den > 0))
            assert cube <= 8.00001*j*j
            root = np.sqrt(w)
            l = np.linalg.norm(root, 2)
            cap = (8*j*j)**(4/13)*(l*j*j)**(2/13)
            assert w.sum() <= cap*np.count_nonzero(w)**(7/13)*(1+1e-8)
            assert w.sum() <= cap**(13/20)*root.sum()**.7*(1+1e-8)

    # Construct the lower-bound frame and one fixed profile at q=3.
    q = 3
    sites = list(product(range(q), repeat=4))
    n = len(sites)
    allowed = set(connections(q))
    adj = np.array([[tuple((x-y) % q for x, y in zip(i, j)) in allowed
                     for j in sites] for i in sites], dtype=float)
    d = len(allowed)
    edges = np.argwhere(np.triu(adj, 1))
    frame = np.zeros((n*(1+d), n))
    frame[:n] = np.eye(n)/np.sqrt(2)
    for j, (a, b) in enumerate(edges):
        frame[n+2*j:n+2*j+2, a] = 1/(2*np.sqrt(d))
        frame[n+2*j:n+2*j+2, b] = np.array([1., -1.])/(2*np.sqrt(d))
    assert np.allclose(frame.T @ frame, np.eye(n))
    w, v = np.linalg.eigh(adj)
    root = (v*np.sqrt(2*np.maximum(-w, 0))) @ v.T
    assert np.allclose(root @ root, 2*positive_part(-adj))
    amp = .1/d
    diag = amp*root @ rng.choice([-1, 1], n)
    signs = rng.choice([-1, 1], len(edges))
    profile = 1+np.r_[2*diag, .2*np.column_stack((signs, -signs)).ravel()]
    cov = (frame.T*profile) @ frame
    expected = np.diag(1+diag)
    expected[tuple(edges.T)] = expected[tuple(edges[:, ::-1].T)] = amp*signs
    assert np.allclose(cov, expected)
    mass = n*d*amp**2
    c, low, high = design_weight(frame, mass, steps=80)
    delta = cov-np.eye(n)*np.trace(cov)/n
    assert np.linalg.eigvalsh(c).min() > -1e-10
    assert low <= high+1e-10 and low > .99*high
    assert (c*delta**2).sum() >= low-1e-10
    print("300 weighted inequalities, polar compression and optimization passed", low, high)

    # Check the statistic and scale-free calibration independently.
    x = rng.normal(size=(8, n))
    ref = np.random.default_rng(617).normal(size=(113, n))
    for row in x:
        z = row**2/np.mean(row**2)-1
        direct = sum(c[i, j]*(z[i]*z[j]-(4*z[i]+2)*(i == j))
                     for i in range(n) for j in range(n))
        assert np.isclose(direct, score(7*row, c))
    target = np.array([(1+sum(score(ref, c) >= score(row, c)))/114 for row in x])
    assert np.all(pvalue(x, c, rng=np.random.default_rng(617), draws=113) == target)
    print("Observed score, scale and Gaussian reference ranks passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled")
    check_diagonal()
    for prime in (3, 5, 7):
        check_graph(prime)
