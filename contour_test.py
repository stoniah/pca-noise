"""Six contour correction orders at an exactly fixed nonsquare shape."""
from fractions import Fraction
from functools import lru_cache

import numpy as np

from check_contour import contour
from exterior_test import derivatives
from wave_test import mp, reference


@lru_cache(None)
def terms(s, nodes):
    # The first and second roots have laws G(1) and (G(1)+G(-1))/2.
    a = derivatives(s, 1, 6, nodes)
    b = derivatives(s, -1, 6, nodes)
    op = contour(Fraction(3, 4), 6)
    return np.array([[f[0]]+[sum(float(x)*s**p*f[k] for (p, k), x in row.items())
                             for row in op] for f in (a, (a+b)/2)])


def observed(p, s, digits):
    with mp.workdps(digits):
        a, b = reference(9*p-4, p, s)
        return a, (a+b)/2


def run():
    for s in (-1, 1):
        a = terms(s, 84)
        b = terms(s, 116)
        print("threshold", s, "coefficient discrepancy", np.max(abs(a-b)))
        assert np.max(abs(a-b)) < 1e-8
        print("N, root, finite CDF minus approximation through orders 0, 4, 5 and 6")
        for p in (8, 15, 16, 31, 32, 63, 64):
            low = observed(p, s, 100+2*p)
            high = observed(p, s, 150+2*p)
            assert max(abs(x-y) for x, y in zip(low, high)) < 1e-23
            h = (4/(3*(p-.5)**.5))**(4/3)/4
            partial = np.cumsum(b*h**np.arange(7), axis=1)
            for k, x in enumerate(high):
                delta = float(x)-partial[k]
                assert abs(delta[6]) < 4e-7
                if p >= 63:
                    assert abs(delta[6]) < 1e-10
                print(p, k+1, *(f"{delta[j]:+.5g}" for j in (0, 4, 5, 6)), flush=True)


if __name__ == "__main__":
    run()
