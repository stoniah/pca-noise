"""Exact finite checks for determinant-audit.md. Only the standard library."""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, prod
from random import Random


def gamma_moments():
    # Integrate the positive gamma kernel against x^m times the gamma law.
    # After x=y+s the s^j moment of E1(s) is j!/(j+1).
    count = 0
    for a in (Q(1, 100), Q(1, 4), Q(1, 2), Q(1), Q(7, 3), Q(11), Q(400)):
        def moment(j):
            return prod((a+i for i in range(j)), start=Q(1))

        for m in range(16):
            integral = sum(comb(m, j)*moment(m-j)*Q(factorial(j), j+1)
                           for j in range(m+1))
            differentiated = moment(m+1)*sum(1/(a+i) for i in range(m+1))/(m+1)
            assert integral == differentiated
            # Replacing E1(s) by the unit exponential would lose the 1/(j+1).
            if m:
                assert integral < sum(comb(m, j)*moment(m-j)*factorial(j)
                                      for j in range(m+1))
            count += 1
    return count


def haar_mean():
    # A mixture of the cube and axes has the exact sphere fourth moments.
    # Columns need not be independent for the mean of the sum.
    rng = Random(43679)
    count = 0
    for p in range(2, 9):
        vecs = [(u, Q(1, (p+2)*2**p))
                for u in product((-1, 1), repeat=p)]
        vecs.extend(([int(i == j) for j in range(p)], Q(2, p+2))
                    for i in range(p))
        # We included p and both squared normalizing factors in each weight.
        for _ in range(5):
            mat = [[rng.randrange(-7, 8) for _ in range(p)] for _ in range(p)]
            b = [[mat[i][j]+mat[j][i] for j in range(p)] for i in range(p)]
            tr = sum(b[i][i] for i in range(p))
            terms = [(u, w*sum(u[i]*b[i][j]*u[j] for i in range(p) for j in range(p)))
                     for u, w in vecs]
            for i in range(p):
                for j in range(p):
                    actual = sum(w*u[i]*u[j] for u, w in terms)
                    assert actual == Q((i == j)*tr+2*b[i][j], p+2)
                    count += 1
    return count


def block_test():
    rng = Random(23939)
    count = 0
    for m in range(1, 10):
        for length in range(m, 7*m+1):
            # Merge the last short piece into the preceding block.
            cuts = [i*m for i in range(length//m)] + [length]
            z = [rng.randrange(-6, 8) for _ in range(length+1)]
            size = sum(t*t for t in z)
            energy = sum((x-y)**2 for x, y in zip(z, z[1:]))
            a = [rng.randrange(-9, 10) for _ in range(length)]
            for shift in (0, 1):
                w = [z[i]*z[i+shift] for i in range(length)]
                tv = sum(abs(x-y) for x, y in zip(w, w[1:]))
                assert tv**2 <= 4*size*energy
                assert sum(map(abs, w)) <= size
                worst = 0
                total = 0
                for l, r in zip(cuts, cuts[1:]):
                    assert m <= r-l < 2*m
                    pref = [sum(a[l:j+1]) for j in range(l, r)]
                    worst = max(worst, *map(abs, pref))
                    total += pref[-1]*w[r-1]
                    total += sum(s*(w[j]-w[j+1]) for j, s in enumerate(pref[:-1], l))
                assert total == sum(x*y for x, y in zip(a, w))
                assert abs(total) <= worst*(Q(size, m)+2*tv)
                count += 1
    return count


def shell_test():
    # The zero-sum subspace is trivial at length one. At larger lengths
    # compare the pairwise variance with the telescoping path bound.
    count = 0
    for length in range(1, 8):
        for z in product((-1, 0, 1), repeat=length):
            var = length*sum(x*x for x in z)-sum(z)**2
            pairs = sum((z[i]-z[j])**2 for i in range(length) for j in range(i))
            assert var == pairs
            grad = sum((x-y)**2 for x, y in zip(z, z[1:]))
            assert 2*var <= length**3*grad
            count += 1
    return count


def trace_at_rank_loss():
    # Compute E tr((B B^T)^2) directly from independent chi squares.
    # Compare to the Gaussian row formula at p-1 and other integer degrees,
    # and its polynomial continuation at two fractional degrees.
    count = 0
    for p in range(2, 33):
        for delta in (0, Q(1, 1000), Q(1, 2), 1, 2, 5):
            nu = p-1+delta
            main = [nu-i for i in range(p)]
            sub = list(range(p-1, 0, -1))
            diag = [x+y for x, y in zip(main, [0]+sub)]
            assert sum(diag) == nu*p
            raw = sum(x*(x+2) for x in diag)
            raw += 2*sum(x*y for x, y in zip(main, sub))
            assert raw == p*nu*(nu+p+1)
            # At the boundary the last diagonal of the bidiagonal is zero.
            # Its omission from the product does not remove a Gram coordinate.
            if delta == 0:
                assert main[-1] == 0 and diag[-1] == 1
                assert raw != (p-1)*nu*(nu+p)
            count += 1
    return count


if __name__ == "__main__":
    print(f"Degree audit: {gamma_moments()} gamma moments, {haar_mean()} Haar means, "
          f"{block_test()} signed block tests, {shell_test()} path variance tests, "
          f"{trace_at_rank_loss()} raw trace checks")
