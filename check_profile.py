"""Integer tests of the variance comparison in profile.md."""
from itertools import product


def check(matrix, scale):
    # matrix / scale is the orthogonal projection. Work in units of scale^-4.
    n = len(matrix)
    r = range(n)
    assert all(matrix[i][j] == matrix[j][i] and
               sum(matrix[i][k]*matrix[k][j] for k in r) == scale*matrix[i][j]
               for i in r for j in r)
    a = [[x*x for x in row] for row in matrix]
    c = [[scale**2*a[i][j] - sum(a[i][k]*a[k][j] for k in r)
          for j in r] for i in r]
    d = [sum(row) for row in c]
    assert all(d[i] == scale*sum(a[i][j]*(scale-matrix[j][j]) for j in r)
               for i in r)
    assert sum(d) == scale**2*sum(a[i][j] for i in r for j in r if i != j)
    slack = scale*sum(matrix[i][i]*(scale-matrix[i][i])**2 for i in r)
    for codes in product(range(4), repeat=n):
        left = [i for i in r if codes[i] & 1]
        right = [i for i in r if codes[i] & 2]
        cross = sum(c[i][j] for i in left for j in right)
        budget = sum((5, 30, 30, 48)[k]*x for k, x in zip(codes, d))
        assert -120*cross <= budget
        # The critical high variance is 3 + 2 sqrt(2), low variance one.
        # Evaluate directly in Z[sqrt(2)]. Each pair gives one of three products.
        real = radical = 0
        for i in r:
            for j in r:
                count = (codes[i] & 1) + (codes[j] >> 1)
                real += c[i][j]*(1, 3, 17)[count]
                radical += c[i][j]*(0, 2, 12)[count]
        # Also remove the claimed endpoint slack. (2+2 sqrt(2))^2 = 12+8 sqrt(2).
        real = 3000*real - 12*slack
        radical = 3000*radical - 8*slack
        if real < 0:
            assert radical > 0 and 2*radical**2 >= real**2
        elif radical < 0:
            assert real**2 >= 2*radical**2
    return 4**n


def main():
    total = designs = 0
    for n in range(2, 7):
        for v in ([1]*n, list(range(n)), [(-2)**i for i in range(n)]):
            # Conjugate coordinate projections by a rational reflection.
            s = sum(x*x for x in v)
            h = [[s*(i == j)-2*x*y for j, y in enumerate(v)]
                 for i, x in enumerate(v)]
            for rank in range(1, n+1):
                p = [[sum(x*y for x, y in zip(row[:rank], col[:rank]))
                      for col in h] for row in h]
                total += check(p, s*s)
                designs += 1
        total += check([[n*(i == j)-1 for j in range(n)] for i in range(n)], n)
        designs += 1
    print(f"Profile inequality and critical ratio: {total:,} assignments, {designs} designs")
    # Centering in disjoint groups of size 52 with opposed 1 and 6.
    n = 52
    a = [[(n*(i == j)-1)**2 for j in range(n)] for i in range(n)]
    v = [1, 6]*(n//2)
    u = v[::-1]
    av, au = [[sum(x*y for x, y in zip(row, col)) for row in a] for col in (v, u)]
    loss = n*n*sum(x*y for x, y in zip(v, au))-sum(x*y for x, y in zip(av, au))
    assert 4*loss == n**3*(49*(n-1)-50*(n-2)) < 0
    print("Opposed profiles 1 and 6: negative variance difference at block size 52")
    v = [1, 7]*5
    cross = [[(10*(i == j)-1)**2 for j in range(10)] for i in range(10)]
    av = [sum(x*y for x, y in zip(row, v)) for row in cross]
    assert 100*sum(x*y for x, y in zip(av, reversed(v))) == sum(
        x*y for x, y in zip(av, reversed(av)))
    print("Opposed profiles 1 and 7: exact cancellation at block size 10")


if __name__ == "__main__":
    main()
