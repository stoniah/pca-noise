"""Independent arithmetic and simulation checks for the fixed-trace audit."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, prod

from check_orbit_sharp import pairing_counts


def slot_counts(maximum):
    """Count surviving row pairings by connected components of doubled labels.

    First use inclusion-exclusion on coincident slots in each copy for
    fixed cross count. Then invert the decomposition by the component
    containing the smallest label. No traversal of individual pairings.
    """
    all_counts = [Counter({(0, 0): 1})]
    connected = [Counter()]
    for m in range(1, maximum+1):
        totals = Counter()
        for a in range(m+1):
            cross = 2*(m-a)
            one_side = sum((-1)**i * comb(m, i)*comb(2*(m-i), cross)
                           * prod(range(1, 2*(a-i), 2)) for i in range(a+1))
            totals[a] = factorial(cross)*one_side**2
        ans = Counter()
        for size in range(1, m):
            choices = comb(m-1, size-1)
            for a, first_count in connected[size].items():
                for (other, b), weight in all_counts[m-size].items():
                    ans[a+other, b+1] += choices*first_count*weight
        remaining = totals.copy()
        for (a, _), weight in ans.items():
            remaining[a] -= weight
        assert min(remaining.values()) >= 0
        for a, count in remaining.items():
            if count:
                ans[a, 1] = count
        connected.append(+remaining)
        all_counts.append(+ans)
    return all_counts


def radial_check():
    """Differentiate the exact ball mixture for a power-law sphere surrogate.

    Use a density a*x^(a-1) on [0,1] and multiply by a Beta(k,1).
    Also invert the log term at the coincident exponent via its derivative.
    """
    for k, a, x in product((2, 5, 15, 30), (1, 2, 5, 11), (Q(1, 7), Q(4, 5))):
        if k == a:
            # F_ball=x^k(1-k log x), f_ball=-k^2 x^(k-1) log x
            # Test cancellation for a symbolic value of log x.
            for log in (Q(-1, 5), Q(-7, 3)):
                cdf = x**k*(1-k*log)
                f = -k*k*x**(k-1)*log
                df = -k*k*x**(k-2)*((k-1)*log+1)
                assert cdf-x*f/k == x**a
                assert (1-Q(1, k))*f-x*df/k == a*x**(a-1)
        else:
            cdf = (a*x**k-k*x**a)/(a-k)
            f = a*k*(x**(k-1)-x**(a-1))/(a-k)
            df = a*k*((k-1)*x**(k-2)-(a-1)*x**(a-2))/(a-k)
            assert cdf-x*f/k == x**a
            assert (1-Q(1, k))*f-x*df/k == a*x**(a-1)


def exact():
    for m, counts in enumerate(slot_counts(7)[1:], 1):
        if m <= 5:
            assert counts == pairing_counts(m)
        total = sum((-1)**i * comb(2*m, i)*prod(range(1, 4*m-2*i, 2))
                    for i in range(2*m+1))
        assert sum(counts.values()) == total
        assert max(a+b for a, b in counts) == 3*m//2
        if m == 7:
            print(f"Seven slots: {total} admissible pairings, maximum a+b = 10")
    radial_check()
    # Coefficient budgets in powers of n^(-1), with 16th moments.
    window = Q(4, 3)
    assert window*Q(15, 16) == Q(5, 4)
    assert Q(1, 3)+1-window/16 == Q(5, 4)
    assert Q(3, 4)*Q(15, 16) > Q(2, 3)
    assert Q(5, 4)-Q(3, 4) >= Q(1, 3)
    assert Q(3, 2)+Q(1, 3)-Q(1, 16) > Q(5, 3)
    # The coefficient of H and the cubic gradient at both orientations.
    for t in (Q(1, 3), Q(1), Q(3, 2), Q(5)):
        gamma = t*t
        b = (1+t)**2
        assert 3*(b*b-1-3*gamma-gamma**2)-6*(1+gamma)*(b-1-gamma) == 9*gamma
        assert b*(b-1-gamma) == 2*t*b
        assert 8*b*b*(1+gamma)/(gamma**2*(2*t*b)**2) == 2*(1+gamma)/gamma**3
    print("Radial inversion, gradient, and uniform coefficient budgets passed")


def numerical():
    import numpy as np
    from edge_signs import edge, fixed_affine, fixed_shift, fixed_translation

    rng = np.random.default_rng(81527)
    for n, p in ((2, 3), (3, 3), (3, 4), (4, 3)):
        # The four inputs include zeros and a one-cell concentration.
        x = rng.normal(size=(4, n, p))
        x[1] = 1
        x[2] = 0
        x[2, 0, 0] = 1
        x[3, ::2, ::2] = 0
        x /= np.linalg.norm(x, axis=(-1, -2), keepdims=True)
        a, d = fixed_affine(x)
        tr = fixed_translation(x)
        np.testing.assert_allclose(fixed_translation(x, center=0), d)
        signs = np.array(list(product((-1, 1), repeat=n*p))).reshape(-1, n, p)
        b, h = edge(n, p)
        N = n*p
        # Average traces from matrix products over all sign draws.
        for j in range(len(x)):
            y = x[j]*signs
            B = y.transpose(0, 2, 1)@y
            second = np.trace(B@B, axis1=-1, axis2=-2).mean()
            third = np.trace(B@B@B, axis1=-1, axis2=-2).mean()
            alpha = 3*(n+p+2)/(N+8)
            beta = (4*alpha*(n+p+1)-6)/(6*(N+4))
            v = p**3*(third-alpha*second+beta)
            shift = fixed_shift(x[j])
            np.testing.assert_allclose(d[j], shift/h+p*b*v/((N+4)*h*(p/n)**2),
                                       atol=1e-11)
            np.testing.assert_allclose(a[j], max(0.5, 1-shift*(2*b-1-p/n)
                                                 /(2*(p/n)**0.5*b)), atol=1e-11)
            np.testing.assert_allclose(tr[j], d[j]-1.3298635238*shift*(2*b-1-p/n)
                                       /(2*(p/n)**0.5*b), atol=1e-11)
        # Standardized eigenvalues are invariant under transposing and
        # changing the normalizing factor from p to n.
        for y in (x.transpose(0, 2, 1), x*1e160, x*1e-160, abs(x)):
            np.testing.assert_allclose(fixed_affine(y), (a, d), atol=1e-11)
            np.testing.assert_allclose(fixed_translation(y), tr, atol=1e-11)
    print("16 full sign orbits, transpose, batch, sparse and rescaling checks passed")

    # Test the complex cone calculation in the presence of exact isotropy
    # (nonzero vectors whose bilinear squares vanish).
    for n, p in ((5, 9), (8, 8), (9, 6)):
        z = np.zeros((n, p), dtype=complex)
        z[0, :4] = [1, 1j, 2, 1j]
        z[1, 2:4] = [2j, 1]
        x = (z*z).sum(0)
        t = (abs(z)**2).sum(0)
        assert x.sum() == 0 and x[2] == x[3] == 0 and t[2]*t[3] > 0
        predicted = 2*((abs(x)**2).sum()+(t.sum()**2-t@t)/n)/(p+2)
        samples = []
        for _ in range(40):
            # Two independent orthonormal directions in each column.
            frames, tri = np.linalg.qr(rng.normal(size=(200, p, n, 2)))
            # Positive R diagonal is essential for independent Haar frames.
            frames *= np.sign(tri.diagonal(axis1=-2, axis2=-1))[..., None, :]
            l = np.einsum("bjik,kj->bij", frames, z[:2])
            o, tri = np.linalg.qr(rng.normal(size=(200, p, p)))
            o *= np.sign(tri.diagonal(axis1=-2, axis2=-1))[..., None, :]
            y = ((l@o)**2).sum(1)
            samples.extend((abs(y)**2).sum(1))
        se = np.std(samples, ddof=1)/np.sqrt(len(samples))
        score = (np.mean(samples)-predicted)/se
        assert abs(score) < 6
        print(f"Complex cone {n} x {p}, second moment discrepancy {score:.2f} SE")


if __name__ == "__main__":
    exact()
