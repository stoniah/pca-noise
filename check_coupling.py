"""Rational check of the eigenfunction sum rule route in permutation-coupling.md."""
from fractions import Fraction as Q
from math import comb, factorial, prod


def gaussian(n):
    return prod(range(1, n, 2)) if n % 2 == 0 else 0


def patterns(k, largest):
    if k == 0:
        yield ()
    for i in range(1, min(k, largest)+1):
        for rest in patterns(k-i, i):
            yield (i,)+rest


def coefficients(k):
    # For distinct coordinates, multiply E[(X+t)^(4b)] over multiplicities b.
    for pattern in patterns(k, k):
        a = [1]
        for b in pattern:
            c = [0]*(len(a)+2*b)
            for i, x in enumerate(a):
                for j in range(2*b+1):
                    c[i+j] += x*comb(4*b, 2*j)*gaussian(4*b-2*j)
            a = c
        denom = prod(factorial(b) for b in pattern)
        denom *= prod(factorial(pattern.count(b)) for b in set(pattern))
        assert factorial(k) % denom == 0
        yield len(pattern), factorial(k)//denom, a


TABLE = [list(coefficients(k)) for k in range(5)]


def moment(d, e, k):
    m = d+e
    z = -Q(e, m)
    raw = sum(prod(range(m-r+1, m+1))*coef*sum(
        x*gaussian(2*j)*z**j for j, x in enumerate(a))
              for r, coef, a in TABLE[k])
    return raw/prod(d+2*j for j in range(2*k))


def recover(d, e):
    m = d+e
    raw = [moment(d, e, k) for k in range(5)]
    assert raw[0] == 1 and raw[1] == Q(3*d, m*(d+2))

    def central(k):
        return sum(comb(k, j)*(-raw[1])**(k-j)*raw[j] for j in range(k+1))

    v = central(2)
    assert v == Q(24*(d-1), (d+2)**2*(d+4)*(d+6))*(1-Q(3*e, m))
    third_sq = central(3)**2/v**3
    fourth = central(4)/v**2
    l4, l6, l8 = (j*(j+d-2) for j in (4, 6, 8))
    six = ((l8-Q(4, 3)*l4)*fourth-l8-(l8-l4)*third_sq)/(l8-l6)
    eight = fourth-1-third_sq-six
    assert min(six, eight) > 0
    assert l4*third_sq+l6*six+l8*eight == Q(4, 3)*l4*fourth
    # The same equation with the constant mode omitted gives the wrong answer.
    wrong_six = ((l8-Q(4, 3)*l4)*(fourth-1)-(l8-l4)*third_sq)/(l8-l6)
    assert wrong_six-six == Q(4*l4, 3*(l8-l6))
    h4 = comb(d+3, 4)-comb(d+1, 2)
    z4 = Q((d-1)*(d+1), (d+2)*(d+4))
    z6 = Q((d-1)*(d+1)*(d+3), (d+4)*(d+6)*(d+8))
    norm = h4**2*Q(16*(d-2), (d+12)*(d+4))*z6/z4**2
    return six/norm, fourth-1-third_sq-wrong_six


def target(d, e):
    base = Q(11520*(d+2), d**2*(d-1)**2*(d+1)*(d+3)*(d+8)*(d+10)*(d+12))
    if e:
        return base*Q(10*d**3-39*d**2-9*d+148, 10*(d+1)*(d-2)**2)
    return base


def run():
    bad = []
    for e in (0, 1):
        for d in range(3, 103):
            value, miss = recover(d, e)
            assert value == target(d, e)
            if miss < 0:
                bad.append((d, e))
    assert bad
    print("Kurtosis and Laplacian sum rule: 200 agreements,",
          len(bad), "negative eighth masses if the constant is dropped")


if __name__ == "__main__":
    run()
