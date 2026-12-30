"""Sharp exhaustive bounds for the parallel paths in theta.md."""
from fractions import Fraction
from itertools import product
from math import prod


def theta_masses(path_biases):
    """Probabilities of the path product signs modulo simultaneous reversal.

    Each argument is a product of absolute conditional sign-bias limits
    along one path. Pass Fractions for exact results. Cost is exponential
    in the number of paths, independent of their lengths.
    """
    biases = tuple(map(Fraction, path_biases))
    if len(biases) < 2 or any(not 0 <= b <= 1 for b in biases):
        raise ValueError("need at least two path products in [0,1]")
    masses = {}
    for rest in product((1, -1), repeat=len(biases)-1):
        signs = (1,) + rest
        plus = prod((1 + t*b) / 2 for t, b in zip(signs, biases))
        minus = prod((1 - t*b) / 2 for t, b in zip(signs, biases))
        masses[signs] = plus + minus
    return masses


def theta_bound(r, path_biases, alpha):
    """Compute the sharp exhaustive rejection bound for total cycle rank r."""
    if not 0 <= alpha <= 1:
        raise ValueError("require alpha in [0,1]")
    biases = tuple(path_biases)
    d = len(biases) - 1
    if r < d:
        raise ValueError("insufficient cycle rank for the specified paths")
    masses = sorted(theta_masses(biases).values(), reverse=True)
    copies = 1 << (r-d)
    k = (Fraction(alpha) * (1 << r)) // 1
    full, rem = divmod(k, copies)
    total = sum(masses[:full], Fraction())
    if rem:
        total += masses[full] * Fraction(rem, copies)
    return total


if __name__ == "__main__":
    b = Fraction(2, 5)
    print("Two rows, eight columns, maximum conditional sign bias 0.4")
    print("Sharp exhaustive risk at 5%:", float(theta_bound(7, [b*b]*8, Fraction(1,20))))
