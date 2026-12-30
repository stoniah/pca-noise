"""Rational checks for shifted.md and the small size budget in tradeoff.md."""
from fractions import Fraction as Q
from itertools import product


def latent_table(prior):
    table = {}
    for i, j in product((-1, 0, 1), repeat=2):
        def prob(x, p, s):
            return 1-p if not x else Q(p+x*s, 2)
        table[i, j] = sum(w*prob(i, p, s)*prob(j, p, s) for w, p, s in prior)
    assert min(table.values()) >= 0 and sum(table.values()) == 1
    return table


def matched(t, length):
    z = 2*t/(1+t*t)
    root = (1-t*t)/(1+t*t)
    q = 2*z
    assert q <= Q(1, 8) and z*z+root*root == 1
    m = q+(1-q)*z*z
    dev = (1-q)*z*root
    left = [(1-z*z, q, 0), (z*z/2, 1, 1), (z*z/2, 1, -1)]
    right = [(Q(1, 4), m+i*dev, j*z) for i, j in product((-1, 1), repeat=2)]
    for w, p, s in left+right:
        assert 0 < w <= 1 and abs(s) <= p <= 1
    assert latent_table(left) == latent_table(right)
    def target(prior):
        return sum(w*(1+length**2*(p-s*s))**2 for w, p, s in prior)
    diff = length**4*z*z*(1-2*m+z*z)
    assert target(right)-target(left) == diff and diff > 0
    assert sum(w*s*s for w, p, s in left) == sum(w*s*s for w, p, s in right) == z*z


def fit_check():
    import numpy as np
    from tradeoff import adaptive_overlap, decision
    rng = np.random.default_rng(9071)
    for n in (1, 4, 17, 256):
        x, y = rng.normal(size=(2, 7, n))
        x[0, 0] = y[0, 0] = 100
        x[1] = 0
        fit = adaptive_overlap(x, y, clip=False)
        # Direct truncated objective evaluated at the possible minimizers.
        v = (x*y)**2
        direct = v.mean(axis=1)
        for k in range(1, n+1):
            t = 9*np.sqrt(n/k)
            direct = np.minimum(direct, np.minimum(v, t).mean(axis=1)+81/t)
        assert np.allclose(fit, direct)
        for hom in (False, True):
            rej, base, energy, extra, var = decision(x, y, homogeneous=hom, rng=rng, details=True)
            assert np.array_equal(rej, base | energy | extra) and energy[0]
            if hom:
                assert np.allclose(var, np.mean(x*x, axis=1)*np.mean(y*y, axis=1))
            else:
                d = n**(1/3)
                expected = np.minimum(v.mean(axis=1), np.minimum(v, 9*n/d**2).mean(axis=1)
                                      +2.25*d**2/n+2.25/d)
                assert np.allclose(var, expected)
    print("Capped objective, sorted fit and both variance formulas agree")


if __name__ == "__main__":
    for length in range(1, 17):
        for j in (40, 65, 103):
            matched(Q(1, j*length**4), length)
    print("Exact three-point mixture and variance gap verified in 48 cases")
